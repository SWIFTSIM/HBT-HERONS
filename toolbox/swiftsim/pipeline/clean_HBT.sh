#!/bin/bash
#
# Clean up the HBT-HERONS output of a run. This script is copied into the
# HBT-HERONS output folder by start_halo_finding.sh, and cleans up the folder
# it is in. It can be run at any time, and as many times as needed.
#
#  - SubSnap files of the snapshots that have been completed are made read only
#  - SrcSnap files are deleted, apart from those of the last completed snapshot,
#    which are needed if HBT-HERONS is restarted. Once all snapshots have been
#    completed these are deleted too.
#
# The completed snapshots are read from timing.log, which has a line for each
# snapshot (SnapshotIndex SnapshotId ...) written once its outputs are saved.

set -e

HBT_FOLDER=$(cd "$(dirname "$0")" && pwd)
cd "$HBT_FOLDER"

if [ ! -s timing.log ]; then
  echo "No snapshots have been completed (timing.log is missing or empty)"
  exit 1
fi

LAST_INDEX=$(tail -n 1 timing.log | awk '{print $1}')
MAX_INDEX=$(grep '^MaxSnapshotIndex' config.txt | awk '{print $2}')
if [ -z "$MAX_INDEX" ]; then
  echo "Could not read MaxSnapshotIndex from config.txt"
  exit 1
fi
if [ "$LAST_INDEX" -eq "$MAX_INDEX" ]; then
  echo "All snapshots have been completed (last SnapshotIndex = $LAST_INDEX)"
  MAX_INDEX_TO_DELETE=$LAST_INDEX
else
  echo "Last completed SnapshotIndex = $LAST_INDEX (of $MAX_INDEX)"
  MAX_INDEX_TO_DELETE=$((LAST_INDEX - 1))
fi

# Each completed snapshot, as "SnapshotIndex SnapshotId"
awk '{print $1, $2}' timing.log | sort -n -u | while read -r INDEX ID; do
  SNAP_NR=$(printf "%03d" "$ID")

  # Make the SubSnap files read only
  chmod a=r ${SNAP_NR}/SubSnap_${SNAP_NR}.*.hdf5

  # Delete the SrcSnap files
  if [ "$INDEX" -le "$MAX_INDEX_TO_DELETE" ] && ls ${SNAP_NR}/SrcSnap_${SNAP_NR}.*.hdf5 > /dev/null 2>&1; then
    rm ${SNAP_NR}/SrcSnap_${SNAP_NR}.*.hdf5
    echo "Deleted SrcSnap files of snapshot $SNAP_NR"
  fi
done

echo "Done"
