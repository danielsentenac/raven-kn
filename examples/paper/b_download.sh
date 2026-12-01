#!/bin/bash
#   b_download.sh <runs_b> [parallel downloads, default 6]
# Downloads the files of <runs_b>/files.txt (b_long.py windows) into <runs_b>/frames. A file is written
# under a .part name and renamed when complete, so the script can be stopped and run again.
set -e
OUT=$1; N=${2:-6}
mkdir -p $OUT/frames
get() {
    f=$1/frames/${2##*/}
    [ -s "$f" ] && return 0
    curl -sSL --retry 8 --retry-delay 20 -o "$f.part" "$2" && mv "$f.part" "$f" || echo "failed $2" >&2
}
export -f get
xargs -P $N -I{} bash -c 'get "$0" "$1"' $OUT {} < $OUT/files.txt
echo "$(ls $OUT/frames/*.gwf 2>/dev/null | wc -l) of $(wc -l < $OUT/files.txt) files in $OUT/frames"
