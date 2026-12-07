#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install the planners of FastDownwardSolver                               #
#                                                                             #
#    FastDownwardSolver runs the driver of Fast Downward on the task of a     #
#    PlanningBlock [see include/FastDownwardSolver.h]. This script builds     #
#    Fast Downward from its release, and with --with-scorpion also Scorpion   #
#    (a planner built on it, from a fixed commit), under a prefix and with no #
#    root; it is idempotent, doing nothing for a planner already built at the #
#    asked version.                                                           #
#                                                                             #
#        ./install_fast_downward.sh [--prefix=<dir>] [--version=<release>]    #
#                                   [--with-scorpion] [--jobs=<n>]            #
#                                                                             #
#    It needs git, CMake, a C++ compiler and Python 3. The LP heuristics of   #
#    Fast Downward are built if it finds CPLEX (the variable cplex_DIR) or    #
#    SoPlex (soplex_DIR) when it is configured, and are left out otherwise.   #
#    It then prints the line that puts fast-downward.py on the PATH, where    #
#    FastDownwardSolver looks for it by default; the driver of Scorpion is    #
#    given to it by strFDDriver.                                              #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -euo pipefail

version=release-26.6.0
scorpion_commit=1fe247a09e2b
prefix="$HOME/.local/fast-downward"
scorpion=0
jobs=4

for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --with-scorpion) scorpion=1 ;;
    --jobs=*) jobs="${arg#*=}" ;;
    *) echo "unknown argument: $arg" >&2; exit 1 ;;
  esac
done

# clones the repository at the given reference into the directory, unless it
# is there at that reference already, and builds its release configuration
build() {
  local url=$1 ref=$2 dir=$3
  if [ -f "${dir}/.installed-${ref}" ]; then
    echo "${dir} already built at ${ref}."
    return
  fi
  rm -rf "$dir"
  git clone --quiet "$url" "$dir"
  git -C "$dir" checkout --quiet "$ref"
  cmake -S "${dir}/src" -B "${dir}/builds/release" \
        -DCMAKE_BUILD_TYPE=Release > /dev/null
  cmake --build "${dir}/builds/release" -j "$jobs"
  touch "${dir}/.installed-${ref}"
  }

mkdir -p "$prefix"
echo "Building Fast Downward ${version} in ${prefix}/downward..."
build https://github.com/aibasel/downward.git "$version" \
      "${prefix}/downward"
mkdir -p "${prefix}/bin"
ln -sf "${prefix}/downward/fast-downward.py" "${prefix}/bin/fast-downward.py"

if [ "$scorpion" -eq 1 ]; then
  echo "Building Scorpion ${scorpion_commit} in ${prefix}/scorpion..."
  build https://github.com/jendrikseipp/scorpion.git "$scorpion_commit" \
        "${prefix}/scorpion"
fi

echo
echo "To put fast-downward.py on the PATH:"
echo "    export PATH=\"${prefix}/bin:\$PATH\""
if [ "$scorpion" -eq 1 ]; then
  echo "The driver of Scorpion, for strFDDriver of FastDownwardSolver:"
  echo "    ${prefix}/scorpion/fast-downward.py"
fi
