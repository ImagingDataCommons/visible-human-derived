#!/usr/bin/env bash
# Upload DICOM series folders to the review staging bucket, then import each into the review
# DICOM store. Used on 2026-12-01 to fill the store; see PLAN.md, "Review staging".
#
#   review/upload_import.sh <local dir>:<bucket prefix> ...
#
# Local dirs are relative to the repository root. For example:
#   review/upload_import.sh work/ctdicom/VHP-F/coarse/sf:ct/VHP-F/coarse work/xcdicom/VHP-M/sf:xc/VHP-M
# puts the files under gs://vhp_wholebody_volumes/ct/VHP-F/coarse/sf/ and .../xc/VHP-M/sf/.
# The bucket is in idc-converted-data, IDC's staging project; until 2026-12-03 it was
# gs://visible-human-derived-review in idc-external-031.
# Needs gcloud on PATH, signed in with write access to the bucket and the store.
set -uo pipefail
cd "$(dirname "$0")/.."
BUCKET=gs://vhp_wholebody_volumes
# One object per file: GCS stores no MD5 for composite objects, and the IDC submitter manifest declares one.
export CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED=False
STORE=(review-2026-12 --dataset visible-human-derived --project idc-external-031 --location us-central1)
for pair in "$@"; do
  src=${pair%%:*}; dst=${pair#*:}
  t0=$(date +%s)
  echo "$(date +%T) upload $src -> $BUCKET/$dst ($(du -sh "$src" | cut -f1))"
  if ! gcloud storage cp -r "$src" "$BUCKET/$dst/" >/dev/null 2>&1; then
    echo "$(date +%T) UPLOAD FAILED $src"; continue
  fi
  t1=$(date +%s)
  echo "$(date +%T) uploaded in $((t1-t0)) s; importing $BUCKET/$dst/$(basename "$src")/**"
  gcloud healthcare dicom-stores import gcs "${STORE[@]}" --gcs-uri "$BUCKET/$dst/$(basename "$src")/**" 2>&1 | tail -2
  echo "$(date +%T) imported in $(( $(date +%s)-t1 )) s"
done
echo "$(date +%T) ALL DONE"
