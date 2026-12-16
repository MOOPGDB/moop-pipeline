#!/usr/bin/bash
# Compares this repo's copy of the search-index SQL (data_loaders/build_fts_index.sql) with the MOOP
# site's own copy. The site owns that file (MOOPGDB/moop scripts/sql/build_fts_index.sql; agreed in the
# repo split, 2026-12-07); the pipeline keeps an exact copy, because the site's search is written against
# the index layout it builds. A database built from a different copy can break the site's search.
#
#   check_fts_sql.sh [local SQL file]      default: data_loaders/build_fts_index.sql in this repo
#
#   FTS_SQL_URL  the site's raw file, e.g.
#                https://raw.githubusercontent.com/MOOPGDB/moop/main/scripts/sql/build_fts_index.sql
#   FTS_CHECK=0  skip the comparison on purpose (prints a warning)
#
# Exit 0: identical (or FTS_CHECK=0). Exit 1: different, the site's copy cannot be fetched, or no
# FTS_SQL_URL -- stop rather than build databases the site may not be able to search.
# moop_process_genome_data_v2.sbatch runs this at the start of every organism job; CI runs it on every push.
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LOCAL=${1:-$HERE/../data_loaders/build_fts_index.sql}

if [ "${FTS_CHECK:-1}" = 0 ]; then
  echo "WARNING: FTS_CHECK=0: the search SQL was NOT compared with the site's copy" >&2
  exit 0
fi
[ -n "${FTS_SQL_URL:-}" ] || {
  echo "ERROR: FTS_SQL_URL is not set (pipeline.conf): the site's raw build_fts_index.sql" >&2
  echo "       (FTS_CHECK=0 skips the comparison on purpose)" >&2
  exit 1; }
[ -r "$LOCAL" ] || { echo "ERROR: cannot read $LOCAL" >&2; exit 1; }

# the site's copy, fetched fresh each time (a stale cached copy would hide a change)
site=$(mktemp "${TMPDIR:-/tmp}/fts_sql.XXXXXX") || exit 1
trap 'rm -f "$site"' EXIT
if ! curl -fsSL --max-time 30 --retry 2 "$FTS_SQL_URL" -o "$site"; then
  echo "ERROR: cannot fetch the site's search SQL from $FTS_SQL_URL" >&2
  echo "       (no network from this node? FTS_CHECK=0 skips the comparison on purpose)" >&2
  exit 1
fi

if cmp -s "$LOCAL" "$site"; then
  echo "search SQL: identical to the site's copy ($FTS_SQL_URL)"
  exit 0
fi
{
  echo "ERROR: $LOCAL differs from the site's copy ($FTS_SQL_URL)."
  echo "       The site owns that file. Copy it over ours, commit and push, then rerun:"
  echo "         curl -fsSL '$FTS_SQL_URL' -o data_loaders/build_fts_index.sql"
  echo "       Differences (< ours, > site):"
  diff "$LOCAL" "$site" | head -20 | sed 's/^/         /'
} >&2
exit 1
