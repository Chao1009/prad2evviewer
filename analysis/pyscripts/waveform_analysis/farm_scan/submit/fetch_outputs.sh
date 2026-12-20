#!/bin/bash
# fetch_outputs.sh   -- prints the rsync command that copies the farm out/ directory (reductions only) to FS_FETCH_DEST (D7).
# It does not run it: the user runs it (ssh credentials, jump host via ~/.ssh/config).  Never copies evio files or work/.
# First line is a dry run (-n); run it, check the file list, then run the second.
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/farm_config.sh"
fs_check_config FS_FETCH_HOST FS_VOLATILE
SRC="$FS_FETCH_HOST:$FS_VOLATILE/$FS_TAG/out/"
echo "rsync -avn --partial --exclude='*.part' $SRC $FS_FETCH_DEST/"
echo "rsync -av  --partial --exclude='*.part' $SRC $FS_FETCH_DEST/"
