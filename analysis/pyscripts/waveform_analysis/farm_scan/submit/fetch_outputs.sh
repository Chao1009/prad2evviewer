#!/bin/bash
# fetch_outputs.sh   -- prints the two rsync commands that copy the farm out/ directory (reductions only) to FS_FETCH_DEST (D7).
# It does not run them: the user runs them (ssh credentials; FS_SSH_JUMP gives `-e "ssh -J <jump>"`, omitted when empty).  Never copies evio files or work/.
# First line is a dry run (-n); run it, check the file list, then run the second.
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/farm_config.sh"
fs_check_config FS_VOLATILE
[ "$FS_FETCH_HOST" != "SET_ME" ] || { echo "farm_config.sh: set FS_FETCH_HOST first" >&2; exit 1; }
SRC="$FS_FETCH_HOST:$FS_VOLATILE/$FS_TAG/out/"
E=""; [ -z "${FS_SSH_JUMP:-}" ] || E=" -e \"ssh -J $FS_SSH_JUMP\""
echo "rsync -avPn --exclude='*.part'$E $SRC $FS_FETCH_DEST/"
echo "rsync -avP --exclude='*.part'$E $SRC $FS_FETCH_DEST/"
