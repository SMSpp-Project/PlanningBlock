# PlanningBlock

[![Pipeline](https://gitlab.com/smspp/planningblock/badges/develop/pipeline.svg)](https://gitlab.com/smspp/planningblock/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/planningblock/-/badges/release.svg)](https://gitlab.com/smspp/planningblock/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/PlanningBlock/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

`PlanningBlock` is a SMS++ :Block for a classical planning task in the
finite-domain (SAS+) representation, read from the file `output.sas` that the
translator of Fast Downward writes out of a PDDL task, conditional effects
and axioms included. It builds the trees of
sub-Blocks that `LagrangianDualSolver` relaxes, with one `MCFBlock` per state
variable holding the flow on its domain transition graph: with no time index,
linked by the counts of the operators (whose continuous relaxation is the
state equation heuristic), or expanded over a horizon, linked by the
operators of each step (the formulation of van den Briel, Vossen and
Kambhampati for sequential plans) [see `set_structure()`]. Two more
structures use flows over groups of variables, whose Lagrangian dual is the
optimal cost partitioning over their projections, and the star topology of
Gnad and Hoffmann in the shape of `BendersDecompositionSolver`, with the
center in the master and one subproblem per leaf. The initial
state, the goal, the costs and the availability of the operators can be
changed in place, by methods registered in the methods factory (so that a
`StochasticBlock` can apply scenarios to it) or by a `PlanningBlockChange`,
which can be saved in netCDF and undone, and the change reaches the
sub-Blocks as their own Modifications; the copy of a `PlanningBlock` is its
R3 Block. With design costs, an operator can be used only if it is
built, as an arc of a network design problem. `PlanningRelaxationSolver` is
the relaxation of an enumerative Solver (say, `BranchAndXSolver`) over the
prefixes of the plans: the children of a prefix are the operators that
apply to the state it reaches (a `PlanningStepChange`, which moves the
initial state of the `PlanningBlock`), and its bound is its cost plus that
of an inner Solver of the `PlanningBlock` from that state, reoptimized from
one state to the next (e.g., the linear program of the optimal cost
partitioning), with the states reached by a costlier prefix pruned; an
empty node has the lower bound +INF, by which the enumerative Solver
fences it.
`FastDownwardSolver` runs the planner Fast Downward (or one built on it,
such as Scorpion) as an external program on the task as it is, written by
`write_sas()`, and reads back its plan; the planner is a dependency of run
time only, which `tools/install_fast_downward.sh` builds under a prefix
(and `tools/install_fast_downward.ps1` on Windows, both with Scorpion too
by `--with-scorpion`, `-WithScorpion`), called by the installation scripts
of the umbrella with `--toolchain`, a record of `toolchains.tsv` of the
umbrella, whose compiler builds the planner. The driver is started as a
process with its arguments one by one and no shell in between, so
`strFDOptions` is split at white space, each word one argument (e.g.,
`--log-level warning`), and `strFDSearch` is one argument as it is; the
process group of the driver is terminated if it runs past the time limit.
`PlanningSearchSolver` finds an
optimal plan by A* over the states of the task (HDA* on several workers),
with, as the heuristic of a state, the bound of an inner Solver of a copy
of the `PlanningBlock` from that state, reoptimized from one state to the
next as in `PlanningRelaxationSolver`, or the bounds of its dual solutions
(reweighted into tables by `intPSSDualTables`), or the saturated cost
partitioning over projections of the task and over Cartesian abstractions
of its landmark and goal subtasks, or the larger of the two
(`intPSSMaxSCP`), the relaxation solved lazily and its values memoized on
its right-hand sides (`intPSSLPMemo`); it stores the states packed in
bits, finds the applicable operators by a successor generator and prunes
the successors by strong stubborn sets (`intPSSStubborn`), all held by
`PlanningSASTask`; with `intPSSUBSearch` a satisficing search first finds
a plan, and A* then searches only below its cost, proving it optimal or
finding a cheaper one.
`PlanningLMCut` computes the LM-cut heuristic and its disjunctive action
landmarks, which can be rows of the operator-counting linear program of the
structures with no time index, as can the transport rows that
`PlanningSearchSolver` separates (`intPSSTRounds`, `intPSSTState`); and
`PlanningH2` the h^2 mutexes, by which the graphs of the flows can also
lose the arcs that no relevant state uses (the option "h2_disambiguation"
of the `BlockConfig`), next to the options that shrink the graphs by
bisimulation ("bisimulation") and separate the rows of the pairs of
variables that are not factors ("pairs"), and by which
the task can be pruned of the operators that no plan uses before the
structure is built.
The structures with no time index can also have the visit rows of the
facts that the operators need ("visits"), which link the counts of the
operators to whether a plan ever reaches those facts (their big-M rows
being active when the count of the operator has a finite bound, from a
bound on the optimal cost, a soft goal or a budget), and the systematic
groups of kGroups can be completed by a group for each variable in none
("cover"). The operators can be given
budgets, the most times a plan may apply each of them
(`set_operator_budgets()`), which bound the counts of the structures with
no time index, the children of `PlanningRelaxationSolver` and the search
of `PlanningSearchSolver`, which with
`intPSSFrontier` also gives the operators whose budgets have blocked it
when it finds no plan.

On a task with conditional effects the flows with no time index have an
arc to each value an operator may give (sound, weaker than without), the
structures over a horizon refuse the task, the pruning by h^2 is skipped,
LM-cut drops the conditions, and `PlanningSearchSolver` runs without
strong stubborn sets, with the projections alone of `intPSSHeur` and
`intPSSMaxSCP` 3 and 5, and refuses the Cartesian abstractions of 4.
On a task with axioms the derived variables are a function of the primary
ones, evaluated layer by layer after each operator (the stratified
semantics of Thiébaux, Hoffmann and Nebel): in the flows with no time
index only the primary variables move (a derived one keeps in `kStatic`
a graph with no arc of an operator), the derived facts of the preconditions
and of the goal being dropped (a relaxation), the structures over a
horizon refuse a task that asks a derived variable, the pruning by h^2 is
skipped, LM-cut treats the axioms as operators of cost 0, and
`PlanningSearchSolver` runs without strong stubborn sets, its
abstractions over the primary variables, which it refuses if a condition
of a conditional effect asks a derived variable.


## Getting started

These instructions will let you build the `PlanningBlock` module on
your system.

The channels that distribute SMS++ are listed in its [installation
guide](https://gitlab.com/smspp/smspp-project/-/wikis/Installing-SMS++); what
follows is about building the module yourself.

### Requirements

- The [SMS++ core library](https://gitlab.com/smspp/smspp) and its
  requirements.
- [MCFBlock](https://gitlab.com/smspp/mcfblock).
- The headers of [PBeFS](https://github.com/dmeoli/PBeFS) and of
  [ADS](https://github.com/dmeoli/ADS), on which the searches of
  `PlanningSearchSolver` run: CMake downloads their sources, without
  building them, at the commit of PBeFS that `PB_PBEFS_COMMIT` gives [see
  `cmake/PBeFS.cmake`] and at the commit of ADS that PBeFS pins, unless
  `FETCHCONTENT_SOURCE_DIR_PBEFS` and `FETCHCONTENT_SOURCE_DIR_ADS` give
  their sources or installations; the
  makefiles find them at `PBeFS_ROOT` and `ADS_ROOT`.
- Boost, from 1.72 as SMS++, whose Process library starts the driver of
  Fast Downward for `FastDownwardSolver`: it is header-only from Boost 1.80,
  while an older Boost needs its compiled Filesystem library as well (e.g.,
  the package `libboost-filesystem-dev`), which the build then links; on a
  Boost older than 1.86 the build writes a shim of its own for
  `boost/process/v1`.

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration).

Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the library is built, you can use it in your CMake project with:

```cmake
find_package(PlanningBlock)
target_link_libraries(<my_target> SMS++::PlanningBlock)
```

### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `PlanningBlock` has to include a "main makefile" of
the module, which typically is either [makefile-c](makefile-c) including all
necessary libraries comprised the "core SMS++" one, or
[makefile-s](makefile-s) including all necessary libraries but not the "core
SMS++" one (for the common case in which this is used together with other
modules that already include them). These in turn recursively include all the
required other makefiles, hence one should only need to edit the "main
makefile" for compilation type (C++ compiler and its options) and it all
should be good to go. In case some of the external libraries are not at their
default location, it should only be necessary to create the
`../extlib/makefile-paths` out of the `extlib/makefile-default-paths-*` for
your OS `*` and edit the relevant bits (commenting out all the rest).

Check the [SMS++ installation wiki](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration#location-of-external-libraries)
for further details.


## Getting help

If you need support, you want to submit bugs or propose a new feature, you
can [open a new issue](https://gitlab.com/smspp/planningblock/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

### Current Lead Authors

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Contributors


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.


## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.
