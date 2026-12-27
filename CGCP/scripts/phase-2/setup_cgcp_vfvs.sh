#!/bin/bash
# =============================================================================
# CGCP VFVS Setup Script — All 9 Interfaces, ONE Workflow
# =============================================================================
# Builds a proper VirtualFlow (VFVS) root on NIC5 scratch, with the 9 RTC
# interfaces configured as 9 DOCKING SCENARIOS inside a single workflow.
#
# Replaces setup_cgcp_vfuparr.sh. VFUparr is a separate streamlined fork that
# merges VFVS+VFLP, consumes a flat SMILES file and writes loose per-ligand
# output; that output pattern is what exhausted the BeeGFS inode quota. Real
# VFVS stores ligands as hierarchical tar.gz collections and (with
# outputfiles_level=collection) writes ONE output archive per collection, so a
# 10^8-compound screen costs ~10^4 inodes instead of ~10^8.
#
# Why one workflow with 9 scenarios rather than 9 workflows: VFVS docks each
# ligand under every scenario, so the library is traversed, decompressed and
# read ONCE for all 9 interfaces instead of 9 times. One todo list, one set of
# joblines, one report.
#
# Prerequisites:
#   - Receptor PDBQTs at $SCRATCH/rtc-screening/receptors/
#   - Enamine REAL in VirtualFlow ready-to-dock format + its length file
#     (download: https://virtual-flow.org/real-library) — NOT the raw
#     .cxsmiles.bz2 and NOT your own Meeko conversion; REAL ships pre-prepared.
#   - git available on the login node
#
# Usage:
#   bash setup_cgcp_vfvs.sh                 # stage 1: qvina02, exhaustiveness 1
#   STAGE=2 bash setup_cgcp_vfvs.sh         # stage 2: vina, exhaustiveness 16
#
# Author : CGCP Pipeline | Olivier Nsekuye | ULiege GIGA-VIN
# Date   : 2026-12-27
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# PATHS
# -----------------------------------------------------------------------------
# Override on NIC5 if $GLOBALSCRATCH differs: SCRATCH=$GLOBALSCRATCH bash setup_cgcp_vfvs.sh
SCRATCH="${SCRATCH:-${GLOBALSCRATCH:-/scratch/ulg/gigambd/onsekuye}}"
VFVS_ROOT="${VFVS_ROOT:-$SCRATCH/cgcp-vfvs}"
VFVS_REPO="$SCRATCH/VFVS-src"
RECEPTORS="$SCRATCH/rtc-screening/receptors"

# Enamine REAL in VirtualFlow format (downloaded from virtual-flow.org/real-library).
# LIBRARY_DIR is the database root: it holds the 2-letter metatranche folders.
# LENGTH_FILE is the collection-lengths file shipped with the download.
LIBRARY_DIR="${LIBRARY_DIR:-$SCRATCH/rtc-screening/enamine/real-vf}"
LENGTH_FILE="${LENGTH_FILE:-$LIBRARY_DIR/length.all}"

# Temp directory for VirtualFlow. MUST live on scratch, never on the compute
# node's /tmp or /dev/shm -- see the NODE SAFETY note in step 5.
VF_TMP="${VF_TMP:-$SCRATCH/vf_tmp}"

# Which tranches to screen. VFVS subsets the library by filtering the length
# file -- this is the ONLY throttle on library size. '.' = everything (1.4B).
# Start small: '^AA' is a few million compounds and proves the pipeline.
TRANCHE_FILTER="${TRANCHE_FILTER:-^AA}"

# -----------------------------------------------------------------------------
# SLURM settings for NIC5
# -----------------------------------------------------------------------------
# VERIFY THIS. Shell history shows '--account=ceci' was what actually ran on
# NIC5 (under Prof. Twizere's account, host alias nic5-twizere), while
# setup_cgcp_vfuparr.sh carried 'ulg' with the comment "adjust if needed".
# A wrong account means jobs are rejected at submission -- harmless, but check
# with `sacctmgr show assoc user=$USER format=account,partition` on NIC5.
SLURM_ACCOUNT="${SLURM_ACCOUNT:-ceci}"
SLURM_PARTITION="batch"
SLURM_WALLTIME="1-00:00:00"
JOB_LETTER="c"                           # distinguishes this workflow in job names

# ---------------------------------------------------------------------------
# NODE GEOMETRY -- READ THIS BEFORE RAISING ANY OF IT
# ---------------------------------------------------------------------------
# On 2026-12-?? job array 10642398 (cgcp-vfuparr/NSP12-NSP7/submit.sh) crashed
# two NIC5 compute nodes and a third was killed by the sysadmin. Cause: VFUparr's
# dataset_calc.py sized its multiprocessing pool from os.cpu_count() -- 64, the
# node's core count -- while the job reserved --cpus-per-task=4. SLURM's cgroup
# caps which cores you may use, not how many processes you may spawn, so 64
# workers timeshared 4 cores; each spawned vina, which itself defaults to every
# detected core; and 3 array tasks landed on one node. Result: load 127 on 64
# cores, swap exhausted, every process in D state, node unresponsive.
#
# VFVS is structurally immune to that specific failure -- it launches exactly
# queues_per_step queues of cpus_per_queue CPUs each, an explicit bounded
# number, and writes `cpu = <cpus_per_queue>` into every docking config so Vina
# cannot grab the whole node. But the invariant below must always hold:
#
#        QUEUES_PER_STEP * CPUS_PER_QUEUE  ==  CPUS_PER_STEP
#
# and CPUS_PER_STEP is what the job actually reserves. Start at 4 (the same
# footprint the crashed job was supposed to have), confirm with `top` on the
# node that you see exactly that many processes, and only then scale up.
STEPS_PER_JOB=1
CPUS_PER_STEP="${CPUS_PER_STEP:-4}"      # pilot: 4. Full NIC5 node: 64.
QUEUES_PER_STEP="${QUEUES_PER_STEP:-4}"
CPUS_PER_QUEUE=1

# -----------------------------------------------------------------------------
# Screening stage
# -----------------------------------------------------------------------------
# Stage 1 mirrors the FRIA-B1 proposal (Fig. 2): QuickVina2 at exhaustiveness 1
# over the full library. Stage 2 re-docks the stage-1 hits with Vina at
# exhaustiveness 16. Screening 10^8 compounds x 9 interfaces at exhaustiveness
# 8-16 directly is not feasible -- that is why VFVS has multistaging.
STAGE="${STAGE:-1}"
if [ "$STAGE" = "1" ]; then
    DOCKING_PROGRAM="qvina02"
    EXHAUSTIVENESS=1
    REPLICAS=1
elif [ "$STAGE" = "2" ]; then
    DOCKING_PROGRAM="vina"
    EXHAUSTIVENESS=16
    REPLICAS=3
else
    echo "ERROR: STAGE must be 1 or 2 (got '$STAGE')" >&2
    exit 1
fi

# --- Hard guard on the oversubscription invariant (see NODE GEOMETRY above) ---
if [ $((QUEUES_PER_STEP * CPUS_PER_QUEUE)) -ne "$CPUS_PER_STEP" ]; then
    echo "ERROR: QUEUES_PER_STEP($QUEUES_PER_STEP) * CPUS_PER_QUEUE($CPUS_PER_QUEUE)" >&2
    echo "       != CPUS_PER_STEP($CPUS_PER_STEP) -- this oversubscribes the node." >&2
    echo "       Job array 10642398 crashed two NIC5 nodes exactly this way." >&2
    exit 1
fi
if [ "$CPUS_PER_STEP" -gt 64 ]; then
    echo "ERROR: CPUS_PER_STEP=$CPUS_PER_STEP exceeds a NIC5 node (64 cores)." >&2
    exit 1
fi

# --- Scratch path must exist: the sysadmin email for 10642398 cites
# --- /scratch/users/o/n/onsekuye, while these scripts carry
# --- /scratch/ulg/gigambd/onsekuye. Fail early rather than write to nowhere.
if [ ! -d "$SCRATCH" ]; then
    echo "ERROR: SCRATCH does not exist: $SCRATCH" >&2
    echo "       Check \$GLOBALSCRATCH on NIC5 -- the path may have changed to" >&2
    echo "       /scratch/users/o/n/onsekuye. Re-run with SCRATCH=<correct path>." >&2
    exit 1
fi

# -----------------------------------------------------------------------------
# V3 DOCKING BOXES (from verify_docking_boxes.py, 2026-04-12)
# Format: "CENTER_X CENTER_Y CENTER_Z SIZE_X SIZE_Y SIZE_Z"
# -----------------------------------------------------------------------------
declare -A BOXES
BOXES["NSP12-NSP7"]="94.401 73.209 121.340 32.0 46.0 30.0"
BOXES["NSP12-NSP8"]="95.325 117.201 110.709 66.0 50.0 46.0"
BOXES["NSP9-NSP12"]="134.504 168.078 175.149 46.0 40.0 48.0"
BOXES["NSP10-NSP16"]="74.163 22.930 17.098 32.0 44.0 38.0"
BOXES["NSP7-NSP8"]="-9.252 -10.325 -13.930 34.0 40.0 32.0"
BOXES["NSP10-NSP14"]="-7.499 4.093 -19.631 58.0 56.0 72.0"
BOXES["NSP13-Helicase"]="-32.205 12.718 -6.774 42.0 42.0 42.0"
BOXES["NSP12-NSP13"]="200.254 194.151 156.838 30.0 28.0 26.0"
BOXES["NSP15"]="-59.490 39.441 -21.127 34.0 52.0 52.0"

INTERFACES=(
    "NSP12-NSP7" "NSP12-NSP8" "NSP9-NSP12"
    "NSP10-NSP16" "NSP7-NSP8" "NSP10-NSP14"
    "NSP13-Helicase" "NSP12-NSP13" "NSP15"
)

# -----------------------------------------------------------------------------
# Helper: patch one key in a control file, failing loudly if absent.
# Never adds keys -- a missing key means the template changed and the value
# would be silently ignored.
# -----------------------------------------------------------------------------
set_ctrl() {
    local key="$1" val="$2" file="$3"
    python3 -I - "$key" "$val" "$file" <<'PY'
import re, sys
key, val, path = sys.argv[1], sys.argv[2], sys.argv[3]
with open(path) as fh:
    lines = fh.readlines()
for i, line in enumerate(lines):
    if re.match(r'^\s*%s\s*=' % re.escape(key), line):
        lines[i] = '%s=%s\n' % (key, val)
        break
else:
    sys.exit("ERROR: key '%s' not found in %s -- template changed?" % (key, path))
with open(path, 'w') as fh:
    fh.writelines(lines)
PY
}

echo "============================================================"
echo "  CGCP VFVS Setup  --  stage $STAGE ($DOCKING_PROGRAM, exh $EXHAUSTIVENESS)"
echo "  Root: $VFVS_ROOT"
echo "============================================================"

# -----------------------------------------------------------------------------
# GUARD -- vf_prepare_folders.sh deletes output-files/ and workflow/.
# Refuse to touch a root that already holds results.
# -----------------------------------------------------------------------------
if [ -d "$VFVS_ROOT/output-files/complete" ] && \
   [ -n "$(ls -A "$VFVS_ROOT/output-files/complete" 2>/dev/null)" ]; then
    echo ""
    echo "  REFUSING: $VFVS_ROOT/output-files/complete is not empty."
    echo "  A previous screen has results here. Move them aside first,"
    echo "  or set VFVS_ROOT to a new path."
    exit 1
fi

# -----------------------------------------------------------------------------
# STEP 1 -- Fetch VFVS
# -----------------------------------------------------------------------------
echo ""
echo "[1/6] VFVS source..."
if [ -d "$VFVS_REPO/.git" ]; then
    echo "      [SKIP] already cloned: $VFVS_REPO"
else
    git clone --branch vfvs-1 --depth 1 \
        https://github.com/VirtualFlow/VFVS.git "$VFVS_REPO"
    echo "      cloned branch vfvs-1"
fi

mkdir -p "$VFVS_ROOT" "$VF_TMP"
echo "      temp dir on scratch: $VF_TMP"
if [ -d "$VFVS_ROOT/tools" ]; then
    echo "      [SKIP] tools/ already present"
else
    cp -r "$VFVS_REPO/tools" "$VFVS_ROOT/tools"
    echo "      tools/ copied (docking binaries included: $(ls "$VFVS_ROOT/tools/bin" 2>/dev/null | wc -l) files)"
fi
chmod +x "$VFVS_ROOT"/tools/vf_*.sh 2>/dev/null || true

# -----------------------------------------------------------------------------
# STEP 2 -- Receptors
# -----------------------------------------------------------------------------
echo ""
echo "[2/6] Receptors..."
mkdir -p "$VFVS_ROOT/input-files/receptors"
MISSING=0
for iface in "${INTERFACES[@]}"; do
    src="$RECEPTORS/receptor_${iface}.pdbqt"
    if [ -f "$src" ]; then
        cp "$src" "$VFVS_ROOT/input-files/receptors/"
        echo "      ok   $iface"
    else
        echo "      MISSING  $src"
        MISSING=$((MISSING + 1))
    fi
done
if [ "$MISSING" -gt 0 ]; then
    echo ""
    echo "  ABORT: $MISSING receptor(s) missing. Prepare them before continuing."
    exit 1
fi

# -----------------------------------------------------------------------------
# STEP 3 -- One docking scenario per interface
# Paths inside config.txt MUST be relative to tools/, because VirtualFlow
# launches every docking program from there.
# -----------------------------------------------------------------------------
echo ""
echo "[3/6] Docking scenarios..."
SCENARIO_NAMES=""
SCENARIO_PROGRAMS=""
SCENARIO_REPLICAS=""
SCENARIO_FOLDERS=""

for iface in "${INTERFACES[@]}"; do
    scenario="${DOCKING_PROGRAM}_rigid_${iface}"
    sdir="$VFVS_ROOT/input-files/$scenario"
    mkdir -p "$sdir"

    read -r CX CY CZ SX SY SZ <<< "${BOXES[$iface]}"

    # 'cpu' must stay in the file; VFVS overwrites its value with cpus_per_queue.
    cat > "$sdir/config.txt" << CFG
receptor = ../input-files/receptors/receptor_${iface}.pdbqt

center_x = ${CX}
center_y = ${CY}
center_z = ${CZ}

size_x = ${SX}
size_y = ${SY}
size_z = ${SZ}

exhaustiveness = ${EXHAUSTIVENESS}
cpu = ${CPUS_PER_QUEUE}
CFG

    SCENARIO_NAMES="${SCENARIO_NAMES}${SCENARIO_NAMES:+:}${scenario}"
    SCENARIO_PROGRAMS="${SCENARIO_PROGRAMS}${SCENARIO_PROGRAMS:+:}${DOCKING_PROGRAM}"
    SCENARIO_REPLICAS="${SCENARIO_REPLICAS}${SCENARIO_REPLICAS:+:}${REPLICAS}"
    SCENARIO_FOLDERS="${SCENARIO_FOLDERS}${SCENARIO_FOLDERS:+:}../input-files/${scenario}"
    echo "      $scenario  (box ${SX}x${SY}x${SZ})"
done

# -----------------------------------------------------------------------------
# STEP 4 -- Central task list from the REAL collection-lengths file
# Each line is "<tranche>_<collection> <ligand count>"; subsetting is grep.
# -----------------------------------------------------------------------------
echo ""
echo "[4/6] Central task list (todo.all)..."
if [ ! -f "$LENGTH_FILE" ]; then
    echo "      MISSING: $LENGTH_FILE"
    echo ""
    echo "  Download Enamine REAL in VirtualFlow ready-to-dock format from"
    echo "    https://virtual-flow.org/real-library"
    echo "  and point LIBRARY_DIR / LENGTH_FILE at it. Do NOT use the raw"
    echo "  .cxsmiles.bz2 files -- REAL ships already prepared as PDBQT"
    echo "  collections, so scripts 12 and 13 are not needed here."
    exit 1
fi

grep -E "$TRANCHE_FILTER" "$LENGTH_FILE" > "$VFVS_ROOT/tools/templates/todo.all" || true
N_COLL=$(wc -l < "$VFVS_ROOT/tools/templates/todo.all")
N_LIG=$(awk '{s+=$2} END {printf "%d", s+0}' "$VFVS_ROOT/tools/templates/todo.all")
if [ "$N_COLL" -eq 0 ]; then
    echo "      ABORT: filter '$TRANCHE_FILTER' matched no collections."
    exit 1
fi
echo "      filter '$TRANCHE_FILTER' -> $N_COLL collections, $N_LIG ligands"
echo "      x ${#INTERFACES[@]} scenarios = $((N_LIG * ${#INTERFACES[@]})) dockings"

# -----------------------------------------------------------------------------
# STEP 5 -- Control file
# -----------------------------------------------------------------------------
echo ""
echo "[5/6] all.ctrl..."
CTRL="$VFVS_ROOT/tools/templates/all.ctrl"
cp "$CTRL" "$CTRL.shipped"          # keep the original for diffing / comments

set_ctrl job_letter          "$JOB_LETTER"       "$CTRL"
set_ctrl batchsystem         "SLURM"             "$CTRL"
set_ctrl partition           "$SLURM_PARTITION"  "$CTRL"
set_ctrl timelimit           "$SLURM_WALLTIME"   "$CTRL"
set_ctrl steps_per_job       "$STEPS_PER_JOB"    "$CTRL"
set_ctrl cpus_per_step       "$CPUS_PER_STEP"    "$CTRL"
set_ctrl queues_per_step     "$QUEUES_PER_STEP"  "$CTRL"
set_ctrl cpus_per_queue      "$CPUS_PER_QUEUE"   "$CTRL"

set_ctrl collection_folder     "$LIBRARY_DIR"    "$CTRL"
set_ctrl ligand_library_format "pdbqt"           "$CTRL"

# THE INODE FIX: one output archive per collection, not per ligand.
set_ctrl outputfiles_level   "collection"        "$CTRL"

set_ctrl docking_scenario_names        "$SCENARIO_NAMES"    "$CTRL"
set_ctrl docking_scenario_programs     "$SCENARIO_PROGRAMS" "$CTRL"
set_ctrl docking_scenario_replicas     "$SCENARIO_REPLICAS" "$CTRL"
set_ctrl docking_scenario_inputfolders "$SCENARIO_FOLDERS"  "$CTRL"

# Energy sanity filter -- poses above this are docking failures, not weak binders.
set_ctrl energy_check        "true"              "$CTRL"
set_ctrl energy_max          "10000"             "$CTRL"

# NODE SAFETY -- do not change these to /tmp or /dev/shm.
# WORKLOG Entry 039 (2026-03-23): "VirtualFlow /tmp issue fixed -- now uses
# /scratch/ulg/gigambd/onsekuye/vf_tmp", after job 10521154 had to be
# resubmitted. Filling a compute node's local /tmp makes that node unusable
# for every other job on it. VirtualFlow's own defaults (/tmp, /dev/shm) are
# the values that caused it, and /dev/shm is RAM-backed, so at
# QUEUES_PER_STEP=$QUEUES_PER_STEP concurrent queues it risks OOM-ing the node
# outright. Use the proven scratch path instead; with
# outputfiles_level=collection the temp volume per queue is small.
set_ctrl tempdir_default     "$VF_TMP"           "$CTRL"
set_ctrl tempdir_fast        "$VF_TMP"           "$CTRL"

# Per-ligand status logs: useful while validating, costly at full scale.
if [ "$STAGE" = "1" ]; then
    set_ctrl keep_ligand_summary_logs "false"    "$CTRL"
else
    set_ctrl keep_ligand_summary_logs "true"     "$CTRL"
fi

echo "      $(diff "$CTRL.shipped" "$CTRL" | grep -c '^>') key(s) patched; original kept at all.ctrl.shipped"

# -----------------------------------------------------------------------------
# STEP 6 -- SLURM template
# VirtualFlow manages job name, partition, walltime, node count, CPUs and log
# paths itself (from all.ctrl). Only the account and module loads are ours.
# -----------------------------------------------------------------------------
echo ""
echo "[6/6] SLURM template..."
TPL="$VFVS_ROOT/tools/templates/template1.slurm.sh"
if [ -f "$TPL" ]; then
    python3 -I - "$SLURM_ACCOUNT" "$TPL" <<'PY'
import re, sys
account, path = sys.argv[1], sys.argv[2]
with open(path) as fh:
    text = fh.read()
new, n = re.subn(r'(?m)^#SBATCH\s+--account=.*$',
                 '#SBATCH --account=%s' % account, text)
if n == 0:
    sys.exit("WARNING: no --account line in template; set it by hand")
with open(path, 'w') as fh:
    fh.write(new)
print("      --account set to %s (%d line[s])" % (account, n))
PY
else
    echo "      WARNING: $TPL not found -- check tools/templates/"
fi

# -----------------------------------------------------------------------------
# SUMMARY
# -----------------------------------------------------------------------------
cat << SUMMARY

============================================================
  Setup complete -- NOTHING has been submitted yet.
============================================================

Root           : $VFVS_ROOT
Scenarios      : ${#INTERFACES[@]} (one per interface, one shared workflow)
Stage          : $STAGE -- $DOCKING_PROGRAM, exhaustiveness $EXHAUSTIVENESS, $REPLICAS replica(s)
Library        : $LIBRARY_DIR
Task list      : $N_COLL collections / $N_LIG ligands
Output layout  : outputfiles_level=collection  (one archive per collection)

Next steps, all run from $VFVS_ROOT/tools :

  1. Review the control file against its own comments:
       diff all.ctrl.shipped templates/all.ctrl
     The shipped file documents every parameter inline.

  2. Create workflow/ and output-files/  --  THIS DELETES BOTH IF THEY EXIST:
       cd $VFVS_ROOT/tools && ./vf_prepare_folders.sh

  3. Dry run first -- prepares joblines without submitting:
       ./vf_start_jobline.sh 1 1 templates/template1.slurm.sh false 1
     Inspect ../workflow/job-files/main/ before going further.

  4. Submit one jobline as a live test:
       ./vf_start_jobline.sh 1 1 templates/template1.slurm.sh true 1
       ./vf_report.sh -c workflow

  5. Scale out once one jobline completes a collection cleanly. Pick the
     submission delay from the logs -- too short and concurrent joblines
     corrupt the central task list:
       grep "The todo lists for the queues" ../workflow/output-files/jobs/*
     Average that refill time, set the delay just above it, then:
       ./vf_start_jobline.sh 2 50 templates/template1.slurm.sh true <delay>

  6. Rank and extract poses (needs VFTools):
       vfvs_pp_ranking_all.sh
       vfvs_pp_prepare_dockingposes.sh ...

Verify before the full run:
  - SLURM_ACCOUNT="$SLURM_ACCOUNT" is your real CECI project account
  - docking_scenario_inputfolders paths resolve from tools/ (relative, not absolute)
  - TRANCHE_FILTER="$TRANCHE_FILTER" is deliberately a small subset; widen it
    only after a jobline has completed end to end

SUMMARY
