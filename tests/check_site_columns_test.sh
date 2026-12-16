#!/bin/bash
# Checks scripts/check_site_columns.pl with local file:// URLs (no network) against the real schema:
# all present, a missing column, case differences, malformed list, unreachable list, no URL, and
# SITE_COLUMNS_CHECK=0.
set -u
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
CHECK="$REPO/scripts/check_site_columns.pl"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
printf '# test list\ntable\tcolumn\nfeature\tfeature_name\nannotation_source\tannotation_type\n' > "$T/ok.tsv"
printf 'table\tcolumn\nFEATURE\tFeature_Name\n' > "$T/case.tsv"
printf 'table\tcolumn\nfeature\tfeature_name\nannotation_source\tannotation_kind\n' > "$T/missing.tsv"
printf 'table\tcolumn\nfeature feature_name\n' > "$T/bad.tsv"
fails=0
check() {  # check <description> <expected exit> <env...> -- runs the checker on the real schema
  local what=$1 want=$2; shift 2
  env -u SITE_COLUMNS_URL -u SITE_COLUMNS_CHECK "$@" perl "$CHECK" >/dev/null 2>&1; got=$?
  if [ "$got" = "$want" ]; then echo "ok   $what"; else echo "FAIL $what: exit $got, want $want"; fails=$((fails+1)); fi
}
check "all listed columns present -> 0"  0 SITE_COLUMNS_URL="file://$T/ok.tsv"
check "names differ only in case -> 0"   0 SITE_COLUMNS_URL="file://$T/case.tsv"
check "a listed column missing -> 1"     1 SITE_COLUMNS_URL="file://$T/missing.tsv"
check "malformed list -> 1"              1 SITE_COLUMNS_URL="file://$T/bad.tsv"
check "unreachable list -> 2 (warning)"  2 SITE_COLUMNS_URL="file://$T/none.tsv"
check "no SITE_COLUMNS_URL -> 1"         1
check "SITE_COLUMNS_CHECK=0 -> 0"        0 SITE_COLUMNS_CHECK=0 SITE_COLUMNS_URL="file://$T/missing.tsv"
[ $fails -eq 0 ] && echo "all ok" || { echo "$fails failed"; exit 1; }
