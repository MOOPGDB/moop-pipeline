#!/bin/bash
# Checks scripts/check_fts_sql.sh with local file:// URLs (no network): same, different, unreachable,
# no URL, and FTS_CHECK=0.
set -u
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
CHECK="$REPO/scripts/check_fts_sql.sh"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
printf 'BEGIN;\nPRAGMA user_version = 1;\nCOMMIT;\n' > "$T/ours.sql"
cp "$T/ours.sql" "$T/same.sql"
printf 'BEGIN;\nPRAGMA user_version = 2;\nCOMMIT;\n' > "$T/other.sql"
fails=0
check() {  # check <description> <expected exit> <env...> -- runs the checker on ours.sql
  local what=$1 want=$2; shift 2
  env -u FTS_SQL_URL -u FTS_CHECK "$@" bash "$CHECK" "$T/ours.sql" >/dev/null 2>&1; got=$?
  if [ "$got" = "$want" ]; then echo "ok   $what"; else echo "FAIL $what: exit $got, want $want"; fails=$((fails+1)); fi
}
check "identical -> 0"        0 FTS_SQL_URL="file://$T/same.sql"
check "different -> 1"        1 FTS_SQL_URL="file://$T/other.sql"
check "unreachable -> 1"      1 FTS_SQL_URL="file://$T/missing.sql"
check "no FTS_SQL_URL -> 1"   1
check "FTS_CHECK=0 -> 0"      0 FTS_CHECK=0 FTS_SQL_URL="file://$T/other.sql"
[ $fails -eq 0 ] && echo "all ok" || { echo "$fails failed"; exit 1; }
