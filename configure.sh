#!/usr/bin/env bash
# Replace every <KEY> placeholder in this repository with the value set in config.env.
# Usage: sh configure.sh [config.env]
set -euo pipefail
cd "$(dirname "$0")"
CFG="${1:-config.env}"
[ -f "$CFG" ] || { echo "config file $CFG not found" >&2; exit 1; }

n=0
while IFS= read -r line; do
  line="${line%%#*}"                                   # strip comments
  key="$(echo "${line%%=*}" | tr -d '[:space:]')"
  val="$(echo "${line#*=}" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')"
  [ -z "$key" ] || [ "$key" = "$line" ] || [ -z "$val" ] && continue
  export KEY="$key" VAL="$val"
  find . -type f \( -name '*.R' -o -name '*.sh' -o -name '*.py' \
      -o -name '*.md' -o -name '*.cjs' \) ! -name configure.sh -print0 |
    xargs -0 perl -pi -e 's/<\Q$ENV{KEY}\E>/$ENV{VAL}/g'
  echo "  <$key> -> $val"; n=$((n + 1))
done < "$CFG"
echo "Replaced $n placeholder(s)."
left=$(grep -rhoE '<[A-Z_]+_DIR>|<UKB_[A-Z_]+>|<EMAIL>|<USER>|<HPC_HOST>' --include='*.R' --include='*.sh' --include='*.py' . | sort -u | tr '\n' ' ')
[ -n "$left" ] && echo "Still unset: $left"
exit 0
