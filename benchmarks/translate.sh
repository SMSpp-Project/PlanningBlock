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
#   "<domain> <task> <status> <seconds> <axioms> <conditional effects>" to    #
#   <out dir>/manifest-<shard>.txt, the status being ok, timeout or error,    #
#   and the two counts those of the task translated (- if it is not). The     #
#   versions are pinned by the variables below, and so is the time limit of   #
#   a task.                                                                   #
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

# the axioms and the conditional effects of a translated task: the rules,
# and the effects of the operators with at least one condition
counts() {
  python3 - "$1" <<'PY'
import sys
lines = open(sys.argv[1]).read().split('\n')
axioms = sum(1 for l in lines if l == 'begin_rule')
conds, i = 0, 0
while i < len(lines):
    if lines[i] == 'begin_operator':
        i += 2
        i += int(lines[i]) + 1
        n = int(lines[i])
        for e in lines[i + 1:i + 1 + n]:
            conds += int(e.split()[0]) > 0
        i += n
    i += 1
print(axioms, conds)
PY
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
    secs=$(( $(date +%s) - start ))
    if [ "$status" = ok ]; then
      c="$(counts "$out/$dom/$name.sas")"
    else
      rm -f "$out/$dom/$name.sas"
      c="- -"
    fi
    echo "$dom $name $status $secs $c" >> "$manifest"
  done
done

echo "FD $FD_TAG, downward-benchmarks $BENCH_SHA, suite $SUITE" \
     > "$out/VERSION-$shard.txt"
rm -rf "$work"

###############################################################################
