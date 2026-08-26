#!/bin/bash
# One-command DEV napari launcher. Scoped to the napari-dev job + napari_dev_*
# files ONLY, so it never touches the prod napari job or its files.
DEV=/data/user/$USER/napari-dev
cd "$DEV" || exit 1

echo "Cancelling any old napari-dev jobs..."
scancel -u "$USER" --name=napari-dev 2>/dev/null
sleep 3

rm -f napari_dev_connect_*.txt napari_dev_*.log

JOBID=$(sbatch --parsable run-napari-dev.sh)
echo "Submitted DEV job $JOBID. Waiting for napari to start..."

while [ ! -f "napari_dev_connect_${JOBID}.txt" ]; do sleep 2; done
sleep 3
echo ""
cat "napari_dev_connect_${JOBID}.txt"
