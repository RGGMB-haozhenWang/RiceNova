#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
command -v python3 >/dev/null || { echo 'Install Python 3.9+' >&2; exit 1; }
python3 -c 'import sys; sys.exit("Python 3.9+ required") if sys.version_info < (3,9) else None'
for tool in samtools bcftools; do
  if command -v "$tool" >/dev/null; then
    echo "$tool available"
  else
    echo "$tool missing. BAM intake unavailable, TSV and saved reports still work." >&2
  fi
done
kb="${RICENOVA_KB_DIR:-$PWD/261209QTNs}"
v21="${RICENOVA_V21_DIR:-$PWD/data/v21_kb}"
state="${RICENOVA_STATE_DIR:-$PWD/private}"
echo "RiceNova v3 · flat files: $state/bam_checks · V2.1: $v21"
args=(serve --host "${RICENOVA_HOST:-127.0.0.1}" --port "${RICENOVA_PORT:-8650}"
      --state-dir "$state" --kb-dir "$kb" --v21-dir "$v21"
      --data-dir "${RICENOVA_DATA_DIR:-$PWD/data/mock_private}")
case "${RICENOVA_PRODUCTION:-0}" in
  1|true|yes) args+=(--production) ;;
  0|false|no) ;;
  *) echo 'Use RICENOVA_PRODUCTION=0 or 1' >&2; exit 1 ;;
esac
exec python3 cli.py "${args[@]}"
