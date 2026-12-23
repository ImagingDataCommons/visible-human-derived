#!/usr/bin/env bash
# Upload DICOM series folders to a Google Cloud Storage bucket, then import each into a Google Cloud
# Healthcare DICOM store. Used on 2026-12-01 and -02 to fill the review copy, and the bucket was then
# the staging for the IDC submission; see REPORT.md, "Review copy in Google Cloud".
#
#   BUCKET=gs://<bucket> STORE=<store> DATASET=<dataset> PROJECT=<project> LOCATION=<region> \
#     review/upload_import.sh <local dir>:<bucket prefix> ...
#
# Local dirs are relative to the repository root. For example:
#   review/upload_import.sh work/ctdicom/VHP-F/coarse/sf:ct/VHP-F/coarse work/xcdicom/VHP-M/sf:xc/VHP-M
# puts the files under $BUCKET/ct/VHP-F/coarse/sf/ and $BUCKET/xc/VHP-M/sf/, the layout that
# scripts/47_submitter_manifest.py expects.
# Needs gcloud on PATH, signed in with write access to the bucket and the store. The store's Healthcare
# service agent needs read access to the bucket.
set -uo pipefail
cd "$(dirname "$0")/.."
: "${BUCKET:?set BUCKET=gs://<bucket>}" "${STORE:?set STORE}" "${DATASET:?set DATASET}" \
  "${PROJECT:?set PROJECT}" "${LOCATION:?set LOCATION}"
# One object per file: GCS stores no MD5 for composite objects, and the IDC submitter manifest declares one.
export CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED=False
STORE_ARGS=("$STORE" --dataset "$DATASET" --project "$PROJECT" --location "$LOCATION")
for pair in "$@"; do
  src=${pair%%:*}; dst=${pair#*:}
  t0=$(date +%s)
  echo "$(date +%T) upload $src -> $BUCKET/$dst ($(du -sh "$src" | cut -f1))"
  if ! gcloud storage cp -r "$src" "$BUCKET/$dst/" >/dev/null 2>&1; then
    echo "$(date +%T) UPLOAD FAILED $src"; continue
  fi
  t1=$(date +%s)
  echo "$(date +%T) uploaded in $((t1-t0)) s; importing $BUCKET/$dst/$(basename "$src")/**"
  gcloud healthcare dicom-stores import gcs "${STORE_ARGS[@]}" --gcs-uri "$BUCKET/$dst/$(basename "$src")/**" 2>&1 | tail -2
  echo "$(date +%T) imported in $(( $(date +%s)-t1 )) s"
done
echo "$(date +%T) ALL DONE"
