#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install the planners of FastDownwardSolver                               #
#                                                                             #
#    FastDownwardSolver runs the driver of Fast Downward on the task of a     #
#    PlanningBlock [see include/FastDownwardSolver.h]. This script builds     #
#    Fast Downward from its latest release (--version for another one), and   #
#    with --with-scorpion also Scorpion (a planner built on it, from a fixed  #
#    commit), under a prefix and with no root; it is idempotent, building     #
#    again only a planner whose version has changed:                          #
#                                                                             #
#        ./install_fast_downward.sh [--prefix=<dir>] [--version=<release>]    #
#                                   [--with-scorpion] [--jobs=<n>]            #
#                                   [--system] [--env-file=<file>]            #
#                                                                             #
#    It needs git, CMake, a C++ compiler and Python 3. The LP heuristics of   #
#    Fast Downward are built if CPLEX is found (the variable cplex_DIR of     #
#    the environment, which the installation scripts of the umbrella set      #
#    when they have installed CPLEX) and left out otherwise. With --system    #
#    (when run as root) it links fast-downward.py into /usr/local/bin. It     #
#    accepts the arguments common to the installers of the modules of SMS++   #
#    (also --backend, which it does not use), exits with 0 when the planners  #
#    are there, 1 on failure and 2 on a wrong argument, writes the prefix     #
#    (FASTDOWNWARD_ROOT) and the directory of fast-downward.py (BINDIR) into  #
#    the --env-file, and prints how to put fast-downward.py on the PATH,      #
#    where FastDownwardSolver looks for it by default; the driver of          #
#    Scorpion is given to it by strFDDriver.                                  #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -Eeuo pipefail

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.sh of the modules of SMS++, as the CI of  #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, and the clone that follows a repository.                          #
# --------------------------------------------------------------------------- #

# the installation that an error puts back [see set_aside], and the one that
# it removes, if new
SMSPP_OLD=""
SMSPP_NEW=""
smspp_restore() {
  if [ -n "$SMSPP_NEW" ]; then
    rm -rf "$SMSPP_NEW"
  fi
  if [ -n "$SMSPP_OLD" ] && [ -d "${SMSPP_OLD}.old" ]; then
    rm -rf "$SMSPP_OLD"
    mv "${SMSPP_OLD}.old" "$SMSPP_OLD"
  fi
}
trap 'smspp_restore' ERR

# Whether the installation in $1 cannot be changed by this run (e.g., one
# made by root under /opt): it is then used as it is
read_only() {
  if [ -d "$1" ] && [ ! -w "$1" ]; then
    echo "$1 is not writable, so it is used as it is."
    return 0
  fi
  return 1
}

# Whether the installation in $1 is not at the version $2, i.e., whether to
# install it (again): the version is kept in its file .smspp-version, and an
# installation made before that file existed is taken to be at $2
version_differs() {
  [ -d "$1" ] || return 0
  read_only "$1" && return 1
  if [ ! -f "$1/.smspp-version" ]; then
    echo "$2" > "$1/.smspp-version"
    return 1
  fi
  [ "$(cat "$1/.smspp-version")" != "$2" ]
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see mark_version], and put back if
# the installation fails
set_aside() {
  SMSPP_NEW=$1
  if [ -d "$1" ]; then
    rm -rf "$1.old"
    mv "$1" "$1.old"
    SMSPP_OLD=$1
  fi
}

# The version $2 of the installation just made in $1, and the one it
# replaced removed
mark_version() {
  mkdir -p "$1"
  echo "$2" > "$1/.smspp-version"
  rm -rf "$1.old"
  SMSPP_OLD=""
  SMSPP_NEW=""
}

# Clone the repository $1 into $2, or bring the clone up to date, and say
# whether there is something new to build (0) or not (1): with a pattern $3
# (an extended regular expression) the clone goes to the latest tag that
# matches it, otherwise it follows its branch
git_latest() {
  local url=$1 dir=$2 pattern=${3:-} fresh=0 before after tag
  read_only "$dir" && return 1
  if [ ! -d "$dir/.git" ]; then
    SMSPP_NEW=$dir
    git clone -q "$url" "$dir"
    fresh=1
  fi
  before=$(git -C "$dir" rev-parse HEAD)
  if [ -n "$pattern" ]; then
    git -C "$dir" fetch -q --tags --force origin
    tag=$(git -C "$dir" tag --sort=-v:refname | grep -E "$pattern" | head -1)
    [ -n "$tag" ] && git -C "$dir" checkout -q "$tag"
  elif [ "$fresh" -eq 0 ]; then
    git -C "$dir" pull -q --ff-only
  fi
  git -C "$dir" submodule update -q --init --recursive
  after=$(git -C "$dir" rev-parse HEAD)
  SMSPP_NEW=""
  [ "$fresh" -eq 1 ] || [ "$before" != "$after" ]
}

# The common arguments of every installer, in $prefix, $version, $jobs,
# $system, $env_file and $backend, the others left in the array rest; an
# unknown one is left to the installer, which exits with 2
prefix="" version="" jobs="" system=0 env_file="" backend=""
rest=()
for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --jobs=*) jobs="${arg#*=}" ;;
    --system) system=1 ;;
    --env-file=*) env_file="${arg#*=}" ;;
    --backend=*) backend="${arg#*=}" ;;
    *) rest+=( "$arg" ) ;;
  esac
done
if [ -z "$jobs" ]; then
  jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
fi

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
env_out() {
  if [ -n "$env_file" ]; then
    echo "$1=$2" >> "$env_file"
  fi
}
# ----- END smspp installer helpers ----------------------------------------- #

scorpion=0
for arg in "${rest[@]+"${rest[@]}"}"; do
  case "$arg" in
    --with-scorpion) scorpion=1 ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
scorpion_commit=1fe247a09e2b
prefix=${prefix:-$HOME/.local/fast-downward}
# the latest release, the highest tag release-<version>, as the task in
# SAS+ and the search astar(lmcut()) that FastDownwardSolver gives have not
# changed in years; the one built, or release-26.6.0, if the tags cannot be
# read
if [ -z "$version" ]; then
  version=$(git ls-remote --tags --refs --sort=-v:refname \
              https://github.com/aibasel/downward.git 'release-*' \
            | sed -n 's|^.*refs/tags/||p' \
            | grep -E '^release-[0-9]+(\.[0-9]+)+$' | head -1 || true)
  if [ -z "$version" ] && [ -f "${prefix}/downward/.smspp-version" ]; then
    version=$(cat "${prefix}/downward/.smspp-version")
  fi
  version=${version:-release-26.6.0}
fi

# Build the repository $1 at the reference $2 in the directory $3, unless it
# is there at that reference already
build() {
  local url=$1 ref=$2 dir=$3
  # an installation made before the version marker had .installed-<ref>
  if [ -f "${dir}/.installed-${ref}" ] &&
     [ ! -f "${dir}/.smspp-version" ]; then
    echo "$ref" > "${dir}/.smspp-version"
  fi
  if ! version_differs "$dir" "$ref"; then
    echo "${dir} already built at ${ref}."
    return
  fi
  set_aside "$dir"
  git clone --quiet "$url" "$dir"
  git -C "$dir" checkout --quiet "$ref"
  cmake -S "${dir}/src" -B "${dir}/builds/release" \
        -DCMAKE_BUILD_TYPE=Release > /dev/null
  cmake --build "${dir}/builds/release" -j "$jobs"
  mark_version "$dir" "$ref"
  }

mkdir -p "$prefix"
echo "Building Fast Downward ${version} in ${prefix}/downward..."
build https://github.com/aibasel/downward.git "$version" \
      "${prefix}/downward"
mkdir -p "${prefix}/bin"
ln -sf "${prefix}/downward/fast-downward.py" \
       "${prefix}/bin/fast-downward.py"
if [ "$system" -eq 1 ]; then
  ln -sf "${prefix}/bin/fast-downward.py" /usr/local/bin/fast-downward.py
fi

if [ "$scorpion" -eq 1 ]; then
  echo "Building Scorpion ${scorpion_commit} in ${prefix}/scorpion..."
  build https://github.com/jendrikseipp/scorpion.git "$scorpion_commit" \
        "${prefix}/scorpion"
fi

env_out FASTDOWNWARD_ROOT "$prefix"
env_out BINDIR "${prefix}/bin"

echo
echo "To put fast-downward.py on the PATH:"
echo "    export PATH=\"${prefix}/bin:\$PATH\""
if [ "$scorpion" -eq 1 ]; then
  echo "The driver of Scorpion, for strFDDriver of FastDownwardSolver:"
  echo "    ${prefix}/scorpion/fast-downward.py"
fi
