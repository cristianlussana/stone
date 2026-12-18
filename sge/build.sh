#!/bin/bash
# Build stone files on SGE, one array task per [[file]] of the config.
#
#   qsub -t 1-2 sge/build.sh 1961-01-01 2026-07-31          # both files (0606, 1818)
#   qsub -t 1   sge/build.sh 1961-01-01 2026-07-31          # 0606 only
#   qsub -t 1-2 sge/build.sh 1961-01-01 2026-07-31 config/other.toml "a b"
#
# Arguments: FIRST LAST [CONFIG] [NAMES]; NAMES = the [[file]] names, in task order
# (default "0606 1818"). Existing output files are replaced (--overwrite).
# Logs: <output dir>/logs/build_<name>_<time>.log, ending with "exit code N".
#$ -P NVE-Flom
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=4G,mem_free=4G,h_data=4G
#$ -l h_rt=03:00:00
#$ -cwd
#$ -o /dev/null
#$ -e /dev/null

FIRST=${1:?first label day YYYY-MM-DD}
LAST=${2:?last label day YYYY-MM-DD}
CONFIG=${3:-config/ngcd_v2609_daily.toml}
read -r -a NAMES <<< "${4:-0606 1818}"
NAME=${NAMES[$(( ${SGE_TASK_ID:-1} - 1 ))]}
OUT=${STONE_LOG_DIR:-/lustre/storeB/project/metkl/klinogrid/wg_daily_observations}
mkdir -p "$OUT/logs"
LOG=$OUT/logs/build_${NAME}_$(date +%Y%m%dT%H%M).log

source ~/etc/profile_anemoi.sh > /dev/null
export TMPDIR=/lustre/storeB/project/metkl/klinogrid/tmp
mkdir -p "$TMPDIR"
cd ~/projects/stone || exit 1
python3 -m stone build --config "$CONFIG" --from "$FIRST" --to "$LAST" --only "$NAME" \
    --overwrite > "$LOG" 2>&1
rc=$?
echo "exit code $rc" >> "$LOG"
exit $rc
