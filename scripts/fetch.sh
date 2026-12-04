#!/usr/bin/env bash
# Submit an ADQL file as an async job to the ESA Gaia archive, wait, and download the CSV.
#
#   scripts/fetch.sh queries/dr3/02_moment_grid_l5.sql            -> data/dr3/02_moment_grid_l5.csv
#   scripts/fetch.sh queries/dr4/01_map_l6.sql                    -> data/dr4/01_map_l6.csv
#
# Optional login (longer time limits, priority):  scripts/fetch.sh --login USERNAME
# Job URLs are appended to data/jobs.log so a download can be resumed with:
#   curl -L --compressed -b ~/.gaia_cookies JOB_URL/results/result -o OUT.csv
set -euo pipefail
TAP="https://gea.esac.esa.int/tap-server"
JAR="${GAIA_COOKIES:-$HOME/.gaia_cookies}"

if [[ "${1:-}" == "--login" ]]; then
  read -rsp "Gaia archive password for $2: " PW; echo
  curl -s -c "$JAR" -X POST --data-urlencode "username=$2" --data-urlencode "password=$PW" "$TAP/login" -o /dev/null -w "login HTTP %{http_code}\n"
  exit 0
fi

SQL="$1"
REL=$(basename "$(dirname "$SQL")")             # dr3 or dr4
OUT="${2:-data/$REL/$(basename "${SQL%.sql}").csv}"
mkdir -p "$(dirname "$OUT")" data
touch "$JAR"

echo "$(date +%H:%M)  submitting $SQL"
QUERY=$(grep -v '^[[:space:]]*--' "$SQL")       # strip comment lines
RESP=$(mktemp); HDR=$(mktemp)
CODE=$(curl -s --max-time 300 --retry 3 --retry-delay 30 -b "$JAR" -D "$HDR" -o "$RESP" -w '%{http_code}' -X POST "$TAP/tap/async" \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" \
  --data-urlencode "FORMAT=csv" --data-urlencode "PHASE=RUN" \
  --data-urlencode "QUERY=$QUERY") || { echo "curl could not reach the archive (exit $?) for $SQL" >&2; exit 1; }
JOB=$(grep -i '^location:' "$HDR" | head -1 | sed 's/^[Ll]ocation: *//' | tr -d '\r' || true)
if [[ -z "$JOB" ]]; then   # some servers answer 200 with the job XML instead of a redirect
  ID=$(grep -o '<uws:jobId>[^<]*' "$RESP" | sed 's/.*>//' || true)
  [[ -n "$ID" ]] && JOB="$TAP/tap/async/$ID"
fi
if [[ -z "$JOB" ]]; then
  echo "submission failed for $SQL (HTTP $CODE). Server said:" >&2; head -c 2000 "$RESP" >&2; echo >&2; exit 1
fi
echo "$(date -u +%FT%TZ)  $SQL  $JOB" | tee -a data/jobs.log

while :; do
  PHASE=$(curl -s --max-time 60 -b "$JAR" "$JOB/phase" || echo "UNREACHABLE")
  case "$PHASE" in
    COMPLETED) break ;;
    ERROR|ABORTED) echo "$SQL: $PHASE"; curl -s -b "$JAR" "$JOB/error"; echo; exit 1 ;;
    *) printf '%s  %s: %s\n' "$(date +%H:%M)" "$(basename "$SQL")" "$PHASE"; sleep 120 ;;
  esac
done

curl -s -L --compressed -b "$JAR" "$JOB/results/result" -o "$OUT"
echo "done: $OUT ($(wc -l < "$OUT") lines)"
