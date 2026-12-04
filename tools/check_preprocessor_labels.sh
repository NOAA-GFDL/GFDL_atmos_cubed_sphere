#!/usr/bin/env bash
# Check Fortran sources for trailing text on preprocessor directives.
# GNU cpp warns about tokens after #endif and about comments after #if/#ifdef,
# which pollutes build logs and breaks builds configured with -Werror.
#
# Usage: sh tools/check_preprocessor_labels.sh [source_root]
# Exits with status 1 when any offending directive is found.

root=${1:-$(pwd)}
status=0

while IFS= read -r -d '' file; do
  if grep -n -E '^[[:space:]]*#[[:space:]]*(endif|else)[[:space:]]+[^[:space:]]' "$file"; then
    status=1
  fi
  if grep -n -E '^[[:space:]]*#[[:space:]]*(if|ifdef|ifndef|elif)[[:space:]]+[^[:space:]]+[[:space:]]+.*!' "$file"; then
    status=1
  fi
done < <(find "$root" -type f \( -name '*.F90' -o -name '*.F' -o -name '*.h' -o -name '*.inc' \) -print0)

exit "$status"
