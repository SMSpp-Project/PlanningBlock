# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- initial module skeleton generated from ModuleTemplate
- `PlanningBlock` reads a planning task from the file `output.sas` of Fast
  Downward and from netCDF, writes it to netCDF, tells whether a sequence of
  operators is a plan, and builds by `set_structure()` one `MCFBlock` per
  state variable on its domain transition graph, with no time index and the
  counts of the operators (`kStatic`) or over a horizon and the operators of
  each step (`kTimeExpanded`), linked by rows of the father that
  `LagrangianDualSolver` relaxes; `set_plan_solution()` writes a plan into
  the Variables of the structure, and `is_feasible()` checks the rows of the
  father as well
- with its static `Variable` configured to 1, the `Variable` of the
  operators of a `PlanningBlock` are continuous, i.e., the problem is the
  continuous relaxation of the structure; with no bound on the optimal cost,
  the counts of `kStatic` are bounded by the number of states, which some
  optimal plan does not exceed
- the unit test checks, with no Solver, a gripper task and a line task: the
  plans, the netCDF round trip, and the plans written into both structures,
  which satisfy all the rows until an operator is taken away
- `PlanningBlock` changes the initial state, the goal, the costs and the
  availability of the operators in place (`chg_init()`, `chg_goal()`,
  `chg_costs()`, `open_ops()`, `close_ops()`), issuing a `PlanningBlockMod`:
  in the structure the supply of an `MCFBlock` moves, the arcs into its sink
  (now one from each value, those other than the goal one closed) and the
  arcs of the operators are closed and opened, the `Variable` of a disabled
  operator is fixed to 0, and the coefficients of the `Objective`, and with
  `kStatic` the bounds on the counts, follow the costs; the unit test
  checks them on the line task in both structures

### Changed

- the makefiles of a new module give its shared library by default on Linux
  and on macOS, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

