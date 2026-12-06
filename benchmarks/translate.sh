#!/usr/bin/env bash
###############################################################################
#                                                                             #
#   Translates the PDDL tasks of a suite of downward-benchmarks into the      #
#   finite-domain representation of Fast Downward (output.sas), which         #
#   PlanningBlock::load() reads.                                              #
#                                                                             #
#   usage: translate.sh <shard> <shards> <out dir>                            #
#                                                                             #
#   The domains of the suite are split into <shards> shards by their          #
#   position in the sorted list, and shard <shard> (from 0) is translated:    #
#   each task goes to <out dir>/<domain>/<task>.sas, and the line             #
#   "<domain> <task> <status> <seconds>" to <out dir>/manifest-<shard>.txt,   #
#   the status being ok, timeout or error. The versions are pinned by the     #
#   variables below, and so is the time limit of a task.                      #
#                                                                             #
###############################################################################

set -euo pipefail

FD_TAG="${FD_TAG:-release-24.06.1}"
BENCH_SHA="${BENCH_SHA:-e21d49c2cb61d147a46c5966f2581bf6fd422b9f}"
SUITE="${SUITE:-optimal_strips}"
TIME_LIMIT="${TIME_LIMIT:-1800}"     # seconds per task
MEM_LIMIT="${MEM_LIMIT:-7340032}"    # KiB per task (ulimit -v)

shard="$1"
shards="$2"
out="$(realpath -m "$3")"
mkdir -p "$out"
work="$(mktemp -d)"

git clone --quiet --depth 1 --branch "$FD_TAG" \
    https://github.com/aibasel/downward.git "$work/downward"
git clone --quiet https://github.com/aibasel/downward-benchmarks.git \
    "$work/bench"
git -C "$work/bench" checkout --quiet "$BENCH_SHA"

# the domains of the suite, those of this shard
mapfile -t domains < <(python3 "$work/bench/suites.py" "$SUITE" |
                       python3 -c 'import json,sys
for d in json.load(sys.stdin): print(d)')
manifest="$out/manifest-$shard.txt"
: > "$manifest"

# the domain file of a task, by the rules of the driver of Fast Downward
domain_of() {
  local dir stem name
  dir="$(dirname "$1")"; name="$(basename "$1")"; stem="${name%.pddl}"
  for d in domain.pddl "$stem-domain.pddl" "${name:0:3}-domain.pddl" \
           "domain_$name" "domain-$name"; do
    if [ -f "$dir/$d" ]; then echo "$dir/$d"; return 0; fi
  done
  return 1
}

for i in "${!domains[@]}"; do
  [ $(( i % shards )) -eq "$shard" ] || continue
  dom="${domains[$i]}"
  mkdir -p "$out/$dom"
  for task in "$work/bench/$dom"/*.pddl; do
    name="$(basename "$task" .pddl)"
    case "$name" in *domain*) continue ;; esac
    status=error
    start=$(date +%s)
    if dfile="$(domain_of "$task")"; then
      set +e
      ( ulimit -v "$MEM_LIMIT"
        cd "$work" &&
        timeout "$TIME_LIMIT" \
          python3 "$work/downward/src/translate/translate.py" \
          "$dfile" "$task" --sas-file "$out/$dom/$name.sas" \
          > "$work/log" 2>&1 )
      rc=$?
      set -e
      if [ $rc -eq 0 ]; then
        status=ok
      elif [ $rc -eq 124 ]; then
        status=timeout
      fi
    fi
    [ "$status" = ok ] || rm -f "$out/$dom/$name.sas"
    echo "$dom $name $status $(( $(date +%s) - start ))" >> "$manifest"
  done
done

echo "FD $FD_TAG, downward-benchmarks $BENCH_SHA, suite $SUITE" \
     > "$out/VERSION-$shard.txt"
rm -rf "$work"

###############################################################################
