# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `tools/install_fast_downward.sh` installs Python by the manager of the
  toolchain where the record `python` of `packages.tsv` names a package,
  so that it builds Fast Downward in MSYS2 too (since SMS++ 0.9.0)

- the budgets of the operators, the most times a plan may apply each of
  them (+INF by default): `set_operator_budgets()`, `chg_operator_budgets()`
  and `get_operator_budgets()` in the methods factory, a `PlanningBlockChange`
  of type `eChgBudget`, the optional variable `Budget` of netCDF, the copy
  and `is_plan()`; the counts of the structures with no time index are
  bounded by them, `write_sas()` leaves out the operators of budget 0, and
  the `PlanningStepChange` of `PlanningRelaxationSolver` takes 1 from the
  budget of its operator, an operator of budget 0 having no child

- the visit rows of the structures with no time index (the option "visits"
  of the extra `Configuration` of the `BlockConfig`, or `set_visit_rows()`):
  a binary variable y per fact that some operator needs (continuous in
  [0, 1] in the continuous relaxation), which a plan that never reaches
  the fact holds at 0, linked to the counts of the operators that reach
  the fact, to those that need it, and, by a big-M from the bound on the
  count of the operator, active when it is finite (with a bound on the
  optimal cost, a soft goal or a finite budget), to each operator that
  needs it; the
  facts of the variables that a plan never leaves again have the rows of
  their re-entry; the right-hand sides follow the initial state

- the option "cover" of the extra `Configuration` (or `set_group_cover()`):
  the systematic groups of kGroups completed by a group for each variable
  in none of them

- `intPSSFrontier` of `PlanningSearchSolver` (0 by default): with 1, when no
  plan is found within the budgets of the operators,
  `get_blocked_operators()` gives those whose budgets have blocked a
  successor, with no plan of the operators available within the budgets
  of these alone (of cost at most the bound on the optimal cost of the
  copy of the heuristic, if it has one); the heuristic is then computed
  without the budgets, and the strong stubborn sets are off whenever some
  budget is finite

- `benchmarks/translate.sh` writes in the manifest of each shard also the
  number of axioms and of conditional effects of each task translated
  (`-` for one that is not), which the workflow `translate.yml` of the
  umbrella runs on GitHub Actions as the job `translate` does on GitLab;
  a task that runs out of memory has the status `memory`, the last lines
  of the log of a task not translated are kept next to it, `DOMAINS`
  keeps only the domains it lists, and the memory of a task is the 8 GiB
  of the IPC 2023

- axioms in `PlanningBlock`, with the stratified semantics of Thiébaux,
  Hoffmann and Nebel (2005): `load()` reads the axiom layers of the
  variables and the rules of output.sas (`Axiom`, `has_axioms()`,
  `is_derived()`, `get_layer()`, `get_axioms()`), `write_sas()` writes
  them back, `load()` from memory takes them, and netCDF has the optional
  variable `Layer` and dimension `NumAxioms` with `AxiomVar`, `AxiomValue`,
  `AxiomCondStart`, `AxiomCondVar` and `AxiomCondVal`; `evaluate_axioms()`
  extends a state, the derived variables reset to their defaults and the
  rules applied layer by layer to a fixed point, and `applicable()`,
  `apply_op()`, `is_goal()` and `is_plan()` read extended states;
  `chg_init()` refuses a value of a derived variable other than its
  default; `PlanningSASTask` packs the derived variables after the primary
  ones and evaluates the axioms by forward chaining with counters after
  each operator and in the initial state; in kStatic and kGroups only the
  primary variables move (a derived one keeps in kStatic a graph with no
  arc of an operator, the flow at its default), the derived facts of the
  preconditions and of the goal being dropped, kTimeExpanded and kStar
  throw `std::invalid_argument` on a task that asks a derived variable,
  `prune_task()` returns
  `PlanningH2::kSkipped`, LM-cut treats the axioms as operators of cost 0,
  and `PlanningSearchSolver` runs without strong stubborn sets, its
  abstractions over the primary variables, and throws
  `std::invalid_argument` with those of `intPSSHeur` and `intPSSMaxSCP` 3
  to 5 if a condition of a conditional effect asks a derived variable;
  test/derived.sas, of optimal cost 3, is the unit test case, which, as
  the tasks with conditional effects, the `FastDownwardSolver` of A* with
  LM-cut refuses and that of blind A* solves

- conditional effects in `PlanningBlock`: `load()` reads the conditions of
  the effects of output.sas, kept in the order of the file
  (`Effect::f_cond`, `has_conditional_effects()`), `write_sas()` writes
  them back and netCDF has the optional dimension `NumEffectConds` with
  `EffectCondStart`, `EffectCondVar` and `EffectCondVal`; `apply_op()`,
  `is_plan()` and `PlanningSASTask` read the conditions in the state before
  the operator, the last effect that fires on a variable winning, and two
  unconditional effects on a variable with different values are refused,
  as is a prevail condition on the variable of a conditional effect;
  kStatic and kGroups give an operator an arc from each node to every node
  of the product of the values its effects may give there, with the
  conditions in the default and systematic groups, kTimeExpanded and kStar
  throw `std::invalid_argument`, `prune_task()` returns the new
  `PlanningH2::kSkipped`, LM-cut drops the conditions, the transport rows
  count a conditional producer only if it fixes the variable, and no
  consumer with a conditional effect on the variable of the fact, and
  `PlanningSearchSolver` runs without strong stubborn sets, with the
  projections alone of `intPSSHeur` and `intPSSMaxSCP` 3 and 5 [see PBeFS]
  and throws `std::invalid_argument` with the Cartesian abstractions of 4;
  test/lights.sas and test/rotate.sas, of optimal costs 7 and 3, are the
  unit test cases, where the `FastDownwardSolver` of A* with LM-cut, which
  Fast Downward does not run on conditional effects, refuses them and the
  new one of blind A* in `FDBSCfg.txt.in` solves them

- `PlanningSASTask`, the task of a `PlanningBlock` in the compact form of a
  search: its states packed in words of bits, the operators applicable to
  a state found by the successor generator (a decision tree on the
  preconditions), the goal test on the packed words, and the strong
  stubborn set of a state computed from the facts (the achievers of an
  unsatisfied goal, all the operators that interfere with an applicable
  one, the achievers of an unsatisfied precondition of one that does not
  apply); it also reads as a factored description of the task
  (variables, ranges, operators with their costs, preconditions and
  effects, goal facts)

- `intPSSStubborn` of `PlanningSearchSolver` (1 by default): the successors
  of a state are only those of the applicable operators of a strong
  stubborn set of it, the pruning being given up if after 1000 states it
  has removed less than 20% of their applicable operators

- `intPSSHeur` 3 of `PlanningSearchSolver`: the heuristic is the saturated
  cost partitioning over the projections of the task on its interesting
  patterns of at most `intPSSSCPSize` variables (2 by default), the maximum
  over one greedy order for the initial state and, with `intPSSSCPOrders`
  greater than 1, the orders of states at the end of random walks that
  raise the heuristic of some of 1000 sampled states, greedy or random by
  `intPSSSCPGreedy`; the projections and the orders are computed on the
  factored description of the `PlanningSASTask`

- `PlanningFactLandmarks`, the fact landmarks of a `PlanningSASTask` by h^m
  with m = 1, i.e., the greatest fixed point over the delete relaxation in
  which the landmarks of a fact are the fact and the intersection over its
  achievers of the union of the landmarks of their preconditions, with the
  orderings that these sets give (natural, and necessary when the earlier
  landmark is a precondition of every achiever of the later one) and the
  layer of each fact in the relaxed exploration, and the facts possibly
  before a fact (reached in the delete relaxation with no achiever of it)

- `intPSSHeur` 4 of `PlanningSearchSolver`: the saturated cost
  partitioning over the Cartesian abstractions of the landmark subtasks,
  one per fact landmark not true in the initial state and one per fact of
  the goal, refined by CEGAR one after the other under the
  costs that the previous ones leave, with the orders of `intPSSHeur` 3;
  `intPSSHeur` 5 puts the projections of 3 and the Cartesian abstractions
  of 4 in one store; `intPSSCartStates` (100000 by default) bounds the
  abstract states of all of them, `intPSSCartTrans` (1000000) the
  transitions of each, `dblPSSCartTime` (0, no limit) their time; with
  `intPSSCartInit` 1 (the default) the abstraction of a landmark l is
  refined from the Cartesian set of the facts possibly before l (reached
  in the delete relaxation with no achiever of l), with 0 from the initial
  state alone

- `intPSSDeadEnds` of `PlanningSearchSolver` (1 by default): with
  `intPSSHeur` 3 to 5 the abstract states that reach no abstract goal are
  the dead ends of the dead-end store, and the search does not generate
  the states that map to them instead of storing them closed

- `PlanningLMCut` (`PlanningLandmarks.h`), the LM-cut heuristic of Helmert
  and Domshlak of the task of a `PlanningBlock` in any state, with the
  disjunctive action landmarks of its cuts and their costs: h^max by a
  generalized Dijkstra over a heap with the precondition choice functions,
  the goal zone by the arcs of zero cost, and h^max updated incrementally
  after each cut; operators of zero cost are allowed

- the landmark rows of kStatic and kGroups (`set_landmark_rows()`, or the
  option `landmarks` of the BlockConfig): the dynamic rows
  sum_{o in L} Y_o >= 1 of the landmarks of LM-cut at the initial state in
  the AbstractBlock of the operators, removed and added as the initial
  state, the goal, the costs and the availability change

- `PlanningH2` (`PlanningMutexes.h`), the h^2 mutexes of the task, forward
  from the initial state and backward from the goal, alternated until a
  pass finds no new one, within a time and a memory budget, with the facts
  in no relevant state and the dead operators; `prune_task()` (or the
  options `h2`, `h2_time` and `h2_memory` of the BlockConfig) removes the
  dead operators from the task before the structure is built, and
  `get_original_op()` gives the index each operator had

- the structure kChoose (5), kStatic or kGroups chosen when the structure is
  set: kGroups when its graphs have at most `choice_arcs` arcs and, with a
  `choice_solver`, its relaxation at the initial state is above that of
  kStatic by the factor `choice_ratio` and solved within `choice_time`
  seconds

- the extra Configuration of the BlockConfig of a `PlanningBlock` can be a
  map from the name of each option to its Configuration (`groups`,
  `landmarks`, `h2`, `h2_time`, `h2_memory`, `choice_solver`,
  `choice_ratio`, `choice_arcs`, `choice_time`), the pair of the groups
  being still accepted alone; the unit test checks LM-cut, its landmarks and
  the mutexes on random tasks against the state space, and the landmark rows
  on line.sas and gripper.sas

- initial module skeleton generated from ModuleTemplate

- `PlanningRelaxationSolver`, the RelaxationSolver of an enumeration over
  the prefixes of the plans of a `PlanningBlock` (e.g., by
  `BranchAndXSolver`): `branch()` gives a `PlanningStepChange` per operator
  that applies to the state the prefix reaches, i.e., the change of the
  initial state that the operator makes, and `compute()` bounds the plans
  with the prefix by its cost plus the bound of an inner Solver of the
  `PlanningBlock` from that state (the BlockSolverConfig of the file
  `str_PRS_BSCfg`, in additive mode, reoptimized from one state to the
  next; none, i.e., h = 0, by default), the node being solved when the
  state agrees with the goal and empty when no operator applies or, with
  `intPRSTransp` 1, when a cheaper prefix has reached the same state; the
  unit test finds the optimal plans of both tasks by a depth-first
  branch-and-bound over it

- `tools/install_fast_downward.sh` follows the contract of the installers of
  the modules of SMS++: it accepts `--prefix`, `--version`, `--jobs`,
  `--system` (which links `fast-downward.py` into `/usr/local/bin`),
  `--env-file` and `--backend`, keeps the version of each planner in
  `.smspp-version` (an installation marked by the former
  `.installed-<ref>` is taken as it is) and sets the old one aside until
  the new one is built, in place of removing it first; Fast Downward builds
  its LP heuristics when `cplex_DIR` is in the environment; the new
  `tools/install_fast_downward.ps1` builds Fast Downward on Windows, in
  place of the code of `INSTALL.ps1` of the umbrella

- `write_sas()` writes the task as it is (initial state, goal, costs times a
  scale, the enabled operators named by their indices) in the output.sas
  format of Fast Downward, and `FastDownwardSolver` runs on it the driver of
  Fast Downward or of a planner built on it (`strFDDriver`, `strFDPython`,
  `strFDSearch`, `strFDOptions`, `dblMaxTime`), as an external program in a
  directory of its own, and reads back the plan, the status coming from the
  messages of the search; `tools/install_fast_downward.sh` builds Fast
  Downward (and Scorpion with `--with-scorpion`) under a prefix, and the
  unit test reads `write_sas()` back and, given the driver, which CMake
  passes when it finds it, checks the plans of `FastDownwardSolver`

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

- the structure `kGroups` of `PlanningBlock`, as `kStatic` with one
  `MCFBlock` per group of variables on the transition graph of the
  projection of the task on the group (the pairs of variables that some
  operator links by default, or those of `set_variable_groups()`), whose
  Lagrangian dual is the optimal cost partitioning over these projections

- the structure `kStar` of `PlanningBlock`, the star topology of Gnad and
  Hoffmann over a horizon in the shape of `BendersDecompositionSolver`: the
  `PlanningBlock` holds the operators of the master, its first sub-Block the
  flows of the center (a vertex cover of the interactions by default, or
  that of `set_star_center()`), and each other sub-Block a leaf with its
  flow and its operators

- the containers of `Variable`, rows and bounds that `PlanningBlock` gives
  to its `AbstractBlock`s are deleted with the structure, which they were
  not before

- the unit test checks `kGroups` and `kStar` as the other structures, the
  `Modification`s included

- the setters of `PlanningBlock` (`chg_init()`, `chg_goal()`, `chg_costs()`,
  `open_ops()`, `close_ops()`) take the parameter type lists of the methods
  factory, in a Range and a Subset version, and are registered in it with
  their getters (`get_init()`, `get_goal()`, `get_costs()`,
  `get_available()`), so that a `StochasticBlock` can apply a scenario to a
  `PlanningBlock`; they issue a `PlanningBlockRngdMod` or a
  `PlanningBlockSbstMod`

- `PlanningBlockChange`, a `Change` of the initial state, the goal, the
  costs or the availability of the operators, with its undo and its netCDF
  format, so that a sequence of related tasks can be saved and read back

- the copy of a `PlanningBlock` as its R3 Block, with the maps of the
  solution and of the `Modification`s between the two

- the groups of rows of the leaves of `kStar` are in the order of the
  positions of the leaves, which is the same in every copy, rather than in
  that of their addresses

- the unit test calls the setters and the getters by their names in the
  methods factory, applies a `PlanningBlockChange` and its undo and reads
  it back from netCDF, and maps a solution and some `Modification`s between
  a `PlanningBlock` and its copy

- `set_systematic_groups()` makes the default groups of kGroups the
  interesting patterns of at most k variables, in their systematic order
  (`systematic_groups()`), and
  `set_label_combination()` combines, in the graph of each factor of
  kStatic and kGroups, the operators that induce the same transitions into
  one label, with one set of arcs and one linking row, which keeps the
  value of the relaxation; both are saved in netCDF, and are also given by
  a `SimpleConfiguration<std::pair<int,int>>` as the extra Configuration of
  the BlockConfig

- `set_state_copy()` gives a stage of SDDP the form of SDDiP: the only
  sub-Block is the `PlanningBlock` of the stage, whose initial state is the
  flow out of a source to each value at step 0 (`get_source_var()`), and
  the rows z = x copy the state into these flows, one per value of each
  variable but the last, which is implied; a `LagrangianDualSolver`
  relaxing them gives the Lagrangian cuts, the data and its changes go to
  the stage, and the choice is saved in netCDF. In a stage solved as an
  integer program the flows of the state, into the sink and out of the
  source, are binary

- `set_goal_penalty()` makes the goal soft, each variable that misses it
  costing the penalty on its arc into the sink, which gives the stages of
  SDDP their complete recourse; it is saved in netCDF. With no bound on the
  optimal cost, the penalty times the number of factors (the cost of the
  empty plan at most) is one, so that the counts of `kStatic` and `kGroups`
  are bounded by it and not by the number of states, and so is the big-M
  of their design rows, which a change of the costs updates with the bound

- `set_future_cost()` makes a `PlanningBlock` over a horizon the problem of
  a stage of SDDP: a last sub-Block, a `PolyhedralFunctionBlock`, holds the
  future cost on the final state (the flows into the sink from each value
  at the last step, one-hot, `get_end_state_var()`), and the initial state,
  with the same encoding, goes into the flow conservation rows of step 0
  (`get_state_row()`); the choice is saved in netCDF, and the unit test
  checks the encoding and the round trip

- with its static `Variable` configured to 2, the `Variable` of the
  operators of a `PlanningBlock` are continuous and the design ones stay
  binary, as in a network design problem with continuous flows

- the netCDF format of `PlanningBlock` holds its structure (the attributes
  `Structure` and `StructureValue`), which a `PlanningBlock` read back
  builds unless its `BlockConfig` chooses another: the copies that a
  `TwoStageStochasticBlock` reads for its scenarios, and the whole tree
  written and read back, have the same sub-Blocks; the unit test reads it
  back for every structure

- the design costs of the operators (`set_design_costs()`, saved in netCDF,
  changed by `chg_design_costs()`, which the methods factory has with its
  getter): with them, the `AbstractBlock` of the operators has a binary
  design `Variable` per operator, with its cost, and the rows that let an
  operator be used only if it is built, so that the operators to build can
  be the here-and-now decisions of a `TwoStageStochasticBlock`; `kStar`
  refuses them; the unit test checks them on the gripper task

- `chg_available()`, the setter of the availability of the operators with
  its data (1 enabled, 0 disabled), registered in the methods factory, so
  that a scenario can make operators fail

- `PlanningBlock::get_Solution()`, a `ColVariableSolution` (or, by the
  Configuration, a `RowConstraintSolution` or a `ColRowSolution`) of the
  whole tree, and an empty `Objective` of the `PlanningBlock` and of the
  center of `kStar`, which a `LagBFunction` wants of its inner `Block`: a
  `PlanningBlock` can be the scenario of a `TwoStageStochasticBlock` whose
  Lagrangian dual is solved

- the netCDF format of `PlanningBlock` holds the groups of `kGroups` and the
  center of `kStar` when they have been given, so that a copy read back from
  netCDF, as that of each scenario of a `TwoStageStochasticBlock`, builds
  the same structures; the unit test reads them back

- `benchmarks/translate.sh` and the job `translate` of the CI, run by hand
  with `TRANSLATE_SUITE` set to a suite of downward-benchmarks (e.g.,
  `optimal_strips`), translate its PDDL tasks into the `output.sas` of Fast
  Downward 24.06.1, in 16 shards, each uploaded to the generic package
  `planning-sas` of the project with the status of every task

- `PlanningSearchSolver`, which finds an optimal plan by A* over the states
  of the task (HDA* on `intMaxThread` workers
  when it is greater than 1, on as many as the cores with 0): the
  heuristic of a state is the lower bound, rounded up when the costs are
  integer, of an inner Solver (the BlockSolverConfig of the file
  `str_PSS_BSCfg`; none, i.e., a uniform-cost search, by default) of a
  copy of the `PlanningBlock` with that state as its initial state,
  reoptimized from one state to the next, one copy per worker; a state
  whose inner Solver finds no plan is a dead end, and `dblMaxTime` and
  `intMaxIter` stop the search. `PlanningBlock::applicable()`,
  `apply_op()` and `is_goal()` give the successors and the goals of a
  state, which `is_plan()` and `PlanningRelaxationSolver` now use too; the
  unit test finds the optimal plans of both tasks by A* and by HDA* on two
  workers; `cmake/PBeFS.cmake` fetches the headers of PBeFS (at
  `PB_PBEFS_COMMIT`) and of ADS, as that of `BranchAndXSolver` does

- the potential heuristic of `PlanningSearchSolver`: since the initial
  state enters the relaxation only by the deficits of the nodes of the
  states (`PlanningBlock::get_state_node()`, `get_state_nodes()`), a dual
  solution of the relaxation in one state, whose inner Solver is a
  `CDASolver`, bounds the cost from any other by a look-up per `MCFBlock`;
  `intPSSHeur` 1 orders the states by the maximum of these bounds until
  the lazy A* selects them, 2 uses them alone, from the initial
  state and `intPSSSample` states at the end of random walks, keeping at
  most `intPSSMaxPot` dual solutions, and a dual solution that does not
  bound the value of the relaxation where another was computed is an error

- `intPSSLastPot` of `PlanningSearchSolver` (0 by default): with
  `intPSSHeur` 1, each worker keeps the last dual solution it has read,
  whose bound enters the maximum in the states it generates

- `PlanningSearchSolver::get_bytes_nodes()`, `get_bytes_closed()` and
  `get_bytes_open()`, the memory of the nodes, of CLOSED and of OPEN at its
  largest in the last `compute()`

- `PlanningBlock::is_landmark_on()`, whether a landmark row has
  left-hand side 1

- `intPSSUBSearch` of `PlanningSearchSolver` (0, none, by default): a
  satisficing search over the same states and heuristic gives a plan
  before A*, the greedy best-first search with 1 and the best-first search
  by g + w h with 2, w being `dblPSSUBWeight` (2 by default), each
  evaluating a state when it selects it and stopping after `dblPSSUBTime`
  seconds (0, the default, for no limit but `dblMaxTime`); A* (or HDA*)
  then searches below the cost U of its plan, dropping the states of
  g + h >= U, and either returns an optimal plan cheaper than U or proves
  the plan of cost U optimal, without expanding the states of f = U;
  `get_ub_phase_cost()`, `get_ub_phase_time()`, `get_ub_phase_expanded()`
  and `get_ub_phase_evaluations()` give what the satisficing search found
  and spent, and a `compute()` stopped by `dblMaxTime` or `intMaxIter`
  keeps its plan

- with `intPSSHeur` 1 and no `str_PSS_BSCfg`, the lazy A* of
  `PlanningSearchSolver` takes the bound of the dual solutions as the
  heuristic itself, which it then does not compute again at the selection

- `PlanningBlock::separate_transport_rows()` and `add_transport_rows()`,
  the transport rows of kStatic and kGroups: for a fact u = b whose
  producers all fix the value of a variable v, and a set S of values of v,
  the operators that consume u = b with v in S are at most those that
  produce it leaving v in S, plus the entries of v into S, plus 1 if
  u = b and v is in S in the initial state; they are linear in the operator
  counts, only their right-hand side follows the initial state, and the
  most violated of each pair of u = b and v is found by a minimum cut in
  the domain transition graph of v

- `intPSSTRounds` and `intPSSTState` of `PlanningSearchSolver` (0, none,
  by default): the rounds of separation of the transport rows at the
  initial state, whose rows every worker has, and in every state solved,
  whose rows go to the worker alone; `get_transport_rows_root()` and
  `get_transport_rows_state()` count them

- `PlanningBlock::get_dual_distances()`, for kStatic and kGroups: the
  distances of the state nodes of a factor to its sink under the reduced
  costs of the dual solution written in the `PlanningBlock`, the potentials
  of the nodes and the duals of the linking rows, by Dijkstra over the
  open arcs of positive capacity with lengths max(d_a, 0); a negative
  reduced cost on an arc of infinite capacity throws
  `PlanningBlock::NegativeReducedCost`

- `intPSSDualTables` of `PlanningSearchSolver` (0, none, by default), a bit
  mask: the potentials of the dual solutions kept (bit 0) and of the last
  one of `intPSSLastPot` (bit 1) less these distances, which raises the
  bound from h_P to h_T, h_P <= h_T <= h_LP, at the same cost per state, a
  state at an infinite distance being a dead end; a dual solution whose
  tables exceed its own value, or whose reduced costs are refused, keeps
  h_P, one with tables that disagrees with those kept is not kept, and
  `get_dual_tables_kept()`, `get_dual_tables_last()` and
  `get_dual_tables_refused()` count them

- `intPSSMaxSCP` of `PlanningSearchSolver` (0, none, by default): with 3,
  4 or 5 and `intPSSHeur` 0 to 2, the saturated cost partitionings of
  `intPSSHeur` 3, 4 or 5 are maxed with the heuristic of `intPSSHeur`;
  with `intPSSHeur` 1 the lazy A* stores a state with the look-ups of the
  cost partitionings and of the potentials, and solves the relaxation only
  when it selects the state and the look-ups do not already give its
  heuristic (no inner Solver, a dead end of the abstractions, or a value
  in the memo of `intPSSLPMemo`)

- `intPSSLPMemo` of `PlanningSearchSolver` (0, none, by default): each
  worker keeps at most that many values of the inner Solver by the key of
  the right-hand sides of the relaxation in the state (the nodes of the
  state in the factors, the sides of the landmark and of the transport
  rows), and a state of a key already met takes its value without a
  solve; not used with `intPSSTState`; `get_lp_memo_hits()` counts them

- the option "pairs" of the BlockConfig of `PlanningBlock` (0 by default)
  and `PlanningBlock::generate_dynamic_constraints()`: the pair rows of
  kStatic and kGroups, sum_o c'_o Y_o >= d_g(s), for a default group g of
  kGroups that is not a factor, a cost function c' on the operators and
  the distance d_g(s) from the node of the initial state to the sink in
  the graph of g under c'; the most violated row of each group at the
  current operator counts is found by a linear program, solved by the
  Solver of the BlockSolverConfig in the dynamic_constraints of the
  BlockConfig, and added if its violation is above "pairs_eps" (1e-6), so
  that a :MILPSolver with intRelaxIntVars 2 gives the value of kGroups with
  the groups as factors; only their left-hand sides follow the initial
  state

- the option "bisimulation" of the BlockConfig of `PlanningBlock` (0 by
  default): the graphs of kStatic and kGroups have a node per class of
  the coarsest bisimulation of the assignments, which keeps the value of
  the continuous relaxation in every state; `get_state_nodes()` and
  `get_state_node()` give the classes

- the option "h2_disambiguation" of the BlockConfig of `PlanningBlock` (0
  by default), which implies the pruning of "h2": the graphs of kStatic
  and kGroups lose the arcs of an operator from a node with a fact mutex
  with its preconditions or into a node with a fact mutex with the facts
  true after it, and the arcs into the sink from a node with a fact mutex
  with the goal, which no state reachable from the initial one that can
  reach the goal uses; `prune_task()` keeps the mutexes for it

- the unit test of `PlanningBlock` compares, by a HiGHSMILPSolver if the
  build has one, the continuous relaxations with the three options above
  with those without, along the optimal plans of its tasks

### Changed

- the helpers of the toolchains of `tools/install_*.sh` (`.ps1`) read the
  columns `license` and `users` of `packages.tsv`, the same as in the
  installers of the other modules and in `INSTALL.sh` (`INSTALL.ps1`)

- `tools/install_fast_downward.ps1` installs Python 3 where there is none
  (by Chocolatey, the new record `python` of `packages.tsv`), in place of
  `INSTALL.ps1` of the umbrella

- `FastDownwardSolver` starts the driver of Fast Downward by
  `SMSppRunner`, the runner of the core (`details/SMSppRunner.h` of
  SMS++), in place of its own function on Boost.Process 1: with no shell,
  the null device as its standard input, its standard output and error
  written into the log as they come, in a group of processes of its own
  (a Job Object on Windows) ended at the time limit by `SIGTERM` and, one
  second later, `SIGKILL`, a driver ended by a signal giving 128 plus the
  signal; the module no longer needs Boost.Process, the compiled
  Boost.Filesystem below Boost 1.80 nor the shim of `boost/process/v1`,
  which are gone from CMake, the makefiles and the package configuration
  file

- `tools/install_fast_downward.ps1` takes `-WithScorpion`, as the `.sh`
  takes `--with-scorpion`, and builds Fast Downward and Scorpion in
  `<prefix>\downward` and `<prefix>\scorpion` at the references the
  `.sh` takes, so that the two install the same planners in the same
  places

- `tools/install_fast_downward.sh` and `.ps1` take `--toolchain`
  (`-Toolchain`), the toolchain of `toolchains.tsv` of the umbrella that
  `INSTALL.sh` and `INSTALL.ps1` give them (by default the one of the
  system), whose compiler builds Fast Downward and Scorpion; `.ps1` refuses
  an argument that is none of its parameters, which it took by position

- `tools/install_fast_downward.sh` and `.ps1` take the latest release of Fast
  Downward at run time, and the fallback of its record of `deps.tsv` of the
  umbrella when the latest cannot be read, and Scorpion at the commit of its
  record, in place of the versions written in them

- with `intLogVerb` > 0 `FastDownwardSolver` also writes in the log the
  return code of the driver, whose outcome is still read from the messages
  of the search

- `PlanningSearchSolver`: the length of a random walk, from which the
  orders with `intPSSSCPOrders` and the dual solutions with `intPSSHeur` 2
  are sampled, is drawn from the binomial distribution of
  mean the bound of the initial state over the mean cost of the operators
  (Haslum, Botea, Helmert, Bonet and Koenig, AAAI 2007), instead of
  uniformly between 1 and twice that, and a walk that reaches a state with
  no successor goes on from the initial state

- `PlanningBlock::chg_init()` changes the deficits of each factor once,
  for all the variables changed, from incidence lists of the variables to
  the factors built with the structure (instead of a copy of the initial
  state and a scan of the factors per variable), and issues the abstract
  Modification of the whole change in one channel, new sides of rows only,
  and the physical ones in another, so that a Solver sees one group of new
  right-hand sides per state

- the landmark rows of `PlanningBlock` stay once met: a set that is no
  longer a landmark keeps its row with left-hand side 0 (redundant, the
  operator counts being non-negative), and only a landmark never met
  before adds a row, so that the matrix does not change with the state;
  `get_landmarks()` gives all the sets met

- `PlanningSearchSolver` reads a dual solution from the inner `Solver` only
  if it is kept, stores the potentials of the dual solutions in one array,
  finds the node of each factor of a state once for all of them, finds the
  copy of a worker by a pointer of the thread instead of a map under a
  lock, and builds the copies outside the lock; its OPEN list with
  integer costs up to 2^10 is the bucket queue of the indices of the nodes
  (8 bytes an entry instead of 16, the same order), and `intMaxIter` sizes
  CLOSED at the start

- `PlanningSearchSolver` searches the packed states of the
  `PlanningSASTask` of its `PlanningBlock` instead of the vectors of the
  values of the variables, and finds the successors of a state by the
  successor generator instead of a scan of all the operators; its costs are
  integers of 64 bits when those of the operators are integer and at most
  2^18 (real otherwise), its OPEN list the bucket queue when they are
  integer and at most 2^10 (the heap otherwise), and its sequential A*
  stops as soon as no state in OPEN has an f below the cheapest goal
  generated; the heuristics of `intPSSHeur` are those as before

- the strong stubborn sets of `PlanningSearchSolver` are the pruning object
  of its domain, which the A* and HDA* searches apply to the states they
  expand and give up with their switch-off, instead of a pruning inside the
  successors of the domain; the successors kept are the same

- the nodes of the searches of `PlanningSearchSolver` with integer costs
  store g and h in 32 bits instead of 64, so that they are smaller (32
  bytes instead of 40 with a state of one word); a value that does not fit
  throws `std::overflow_error`

- PBeFS at the commit `0485428` (`PB_PBEFS_COMMIT`), with ADS at `f58eda3`

- the makefiles of a new module give its shared library by default on Linux
  and on macOS, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

### Fixed

- with `intPRSTransp` 1, `PlanningRelaxationSolver` no longer prunes a
  prefix dominated by a cheaper one when the flag `LocalFixingAllowed` of
  the `GlobalInformation` is cleared, i.e., when the tree of an enumerative
  `Solver` is retained across changes of the costs: such a node is not
  empty, and fenced as one it was never opened again after a change

- `FastDownwardSolver` on Windows puts the driver in the Job Object before
  it starts (it is created suspended), so that the translator and the
  search that it starts at once are ended with it at the time limit, and
  under POSIX a driver that cannot be run leaves no zombie, both defects of
  the runner of Boost.Process 1 that it used

- `tools/install_fast_downward.ps1` stops when `choco install` fails,
  in place of going on without the package

- the makefiles also look for the headers of Boost in the directories that
  the compiler searches by itself, where MSYS2 has them: not finding them,
  they took Boost for one older than 1.80 and linked `-lboost_filesystem`,
  which a Boost 1.80 or later does not need and MSYS2 does not have

- the unit test passes to `FastDownwardSolver` an option with its value
  that the driver of Fast Downward takes on every system, `--log-level
  info`, where `--search-memory-limit 2G` made the driver stop on macOS and
  Windows, on which it sets no memory limit; the example of `strFDOptions`
  in the README and in the documentation of the class is the same

- the module builds again with the Boost of SMS++ (1.72 or later), and not
  only with Boost 1.80 or later, which the use of Boost.Process by
  `FastDownwardSolver` required for the whole module: Boost.Process takes
  its paths from the `std::filesystem` (`BOOST_PROCESS_USE_STD_FS`) only
  from Boost 1.80 on, and from the compiled Boost.Filesystem before, which
  CMake and the makefiles now link below 1.80 (and the package
  configuration file finds), so that `FastDownwardSolver` is built on every
  Boost that the rest of the module takes, Boost 1.74 of Debian 12 and
  Ubuntu 22.04 and 1.75 of RHEL 9 among them

- `makefile-s` includes the makefiles of PBeFS and ADS, as `makefile-c`
  does, so that the makefile of the unit test finds their headers for
  `PlanningSearchSolver`

- `FastDownwardSolver::compute()` starts the driver of the planner as a
  process by Boost.Process, with its arguments one by one and no shell in
  between, in place of a command line given to `std::system()`, where
  `strFDOptions` was pasted as it is (and `strFDSearch` between double
  quotes), so that a space or a character of the shell (`;`, `|`, `>`, a
  double quote) in them broke the command or ran another one;
  `strFDOptions` is now split at white space, each word an argument of the
  driver, and the driver runs in a process group of its own (a job object on
  Windows), terminated as a whole 10 seconds after `dblMaxTime` should it
  still run, or at `dblMaxTime` where the driver cannot set a time limit
  (on Windows, where it was not enforced), with `kStopTime`; Boost.Process
  is used, as by `CSPBlock`, with a shim for a Boost older than 1.86

- `PlanningSearchSolver::compute()`, `FastDownwardSolver::compute()` and
  `PlanningRelaxationSolver::compute()` `read_lock()` the `PlanningBlock`
  by a `BlockLock`, unless their identity owns it already (as lent to them), as
  `Block.h` asks of a `Solver` that reads its `Block`: the first two for the
  whole call, `PlanningRelaxationSolver` until its inner `Solver`, which
  locks the `PlanningBlock` itself, is attached and run; a write lock of
  another thread makes them wait, one of another owner in their thread makes
  them return `kBlockLocked` (where `PlanningSearchSolver` threw the
  `std::runtime_error` of the copy of a worker), and an exception gives the
  `PlanningBlock` back

- the strong stubborn set of `PlanningSASTask::strong_stubborn_set()`
  takes all the operators that interfere with an applicable operator of the
  set, and not only the applicable ones: an operator that does not apply in
  the state may apply along a plan before the applicable one, so that
  `PlanningSearchSolver` with `intPSSStubborn` 1, the default, returned
  plans costlier than the optimal ones and no plan on tasks that have one
  (on elevators-opt08-strips p03 56 instead of 55, on logistics00
  probLOGISTICS-11-0 no plan instead of 48), whatever its heuristic. The
  unit test checks on 3000 random small tasks that in every state with a
  plan an operator of the set starts an optimal plan, compares the searches
  with the stubborn sets and without against a Dijkstra on the state space
  on 400 of them (`PSSBSCfg-Stubborn.txt`), and runs them on the two tasks
  where the applicable operators alone lose the optimum

- the saturated cost partitionings of `PlanningSearchSolver` over the
  Cartesian abstractions (`intPSSHeur` 4 and 5, `intPSSMaxSCP` 4 and 5) are
  admissible. The abstraction of a landmark l that is not a fact of the
  goal is not an abstraction of the task: its saturated cost of an
  operator that only moves away from l was below 0 (e.g., -2 for an
  operator that achieves the goal and undoes l), the costs left to the
  next abstractions were above the costs, and the heuristic exceeded the
  optimal cost already in the initial state; in a state where l is behind,
  it also charged the cost of making l true again. Its distances now count
  only on the states whose facts are all possibly before l, of which every
  plan makes l true, the others mapping to one more abstract state, a goal
  with a self-loop of every operator, which keeps its saturated costs
  `>= 0`. The plans were costlier than the optimal ones (50 instead of 48
  on logistics00 probLOGISTICS-11-0, with A* and HDA*, with the stubborn
  sets and without). The Cartesian abstractions of PBeFS, at `920e22e`,
  also export the self-loops of the operators that also move, without
  which the saturated costs of the abstractions of the facts of the goal
  could be below 0 where they should not. The unit test runs A* with
  `intPSSHeur` 4 and 5 (`PSSBSCfg-Stubborn.txt`) against a Dijkstra on 400
  random small tasks and on the task of two variables where the landmark
  gave 5 for 4

- the copy of the `PlanningBlock` that each worker of
  `PlanningSearchSolver` makes has the structure and the options that the
  `PlanningBlock` has, also when they have been changed after its
  `BlockConfig` was applied: the copy applied a clone of the `BlockConfig`,
  which decides the structure again from it, so that its inner `Solver`
  bounded the states on another structure; the new
  `PlanningBlock::get_configured_copy()` gives the copy of `get_R3_Block()`
  with a clone of the `BlockConfig` that is not applied, and
  `test_worker_copy` checks the structure of every copy on 1 and on 2
  workers

- each worker of `PlanningSearchSolver` makes the copy of the
  `PlanningBlock` for its inner `Solver` with the `PlanningBlock`
  `read_lock()`-ed with the identity of the
  `PlanningSearchSolver`, unless it owns it already, and `compute()` throws
  `std::runtime_error` if it cannot: `get_R3_Block()` read it with no lock
  while another `Solver` could write it; `test_copy_locked` checks a
  `PlanningBlock` owned by the entity whose identity is lent and one owned
  by another entity of the same thread. The copy has no weights: those of
  the sub-`Block`, which `PlanningBlock` never gives, are not in the task
  that the search solves, whose costs are those of the operators

- `compute()` of `PlanningSearchSolver`, `PlanningRelaxationSolver` and
  `FastDownwardSolver` holds the mutex of the `Solver` until it ends, a
  throw included, so that a call from another thread waits for it

- `PlanningSearchSolver` builds with Clang 18 (that of Ubuntu 24.04), which
  crashed on the check that the searches see the stubborn sets inside the
  generic lambda of the search: the check is made out of it, on both domains

- `PlanningSearchSolver` has no bound on the states stored with
  `intMaxIter` at `Inf< int >()`, the default of `Solver`, as with 0: a
  `ComputeConfig` with `f_diff` 0, which gives it that default, made the
  search size `CLOSED` for 2^31 - 1 states and fail with `std::bad_alloc`

- `PlanningRelaxationSolver` reports the lower bound +INF of an empty node
  (no operator applies to its state, the inner Solver finds no plan from
  it, or a cheaper prefix has reached it with `intPRSTransp`), rather than
  -INF, with which `BranchAndXSolver` takes the `kInfeasible` as one that
  proves nothing and stops with `kError` at the first empty node

- the unit test reads its `PlanningRelaxationSolver`, `FastDownwardSolver`
  and `PlanningSearchSolver` from the `BlockSolverConfig` files
  `PRSBSCfg.txt`, `FDBSCfg.txt` and `PSSBSCfg.txt`, one Solver per
  variant, each changing only its parameters of the `ComputeConfig` of
  `PRSCfg.txt` or `PSSCfg.txt`, rather than setting them in the code;
  the driver of Fast Downward and its interpreter, which CMake finds, are
  written by CMake from `FDBSCfg.txt.in` into the `FDBSCfg.txt` of the
  build directory, whose path is the argument of the test; so are the
  `PlanningSearchSolver` with the tables of the dual solutions, from
  `PSSBSCfg-Tables.txt` on `PSSCfg-Dual.txt`, the case picked by
  `intPSSHeur` and `intPSSDualTables`, those of `intPSSMaxSCP`, from
  `PSSBSCfg-Max.txt`, compared by their parameters, and the wrong
  `intPSSMaxSCP` refused, from `PSSBSCfg-Bad.txt`

- `PlanningSearchSolver`, `PlanningRelaxationSolver` and
  `FastDownwardSolver` keep in view all the `set_par()` and `get_*_par()` of
  their base, by index and by name, which those they redefine hid when the
  class is the static type of the call (e.g., `set_par( "intMaxIter" , 5 )`
  did not compile)

- the library is compiled with `/bigobj` where the compiler takes it,
  since with MSVC its objects have more sections than the default allows
- `PlanningSearchSolver` keeps no dual solution in a state where its
  inner Solver has none, using the bound of the relaxation alone, rather
  than reading the duals without asking `has_dual_solution()`, which a
  `:MILPSolver` that has none now refuses by throwing

- `PlanningSearchSolver` takes the lower bound of an inner Solver that
  returns `kLowPrecision` (e.g., the bundle method of the Lagrangian dual
  in a state where it does not reach its accuracy), which is still a
  bound, instead of throwing

- the table of the states of `PlanningRelaxationSolver` (`intPRSTransp`)
  is emptied after a change of the goal, of the costs or of the operators
  available, since the costs of the prefixes it holds are no longer
  comparable with the new ones

- `PlanningSearchSolver` and `FastDownwardSolver` keep no Modification,
  which they never read, so that a PlanningBlock changed many times with
  them attached does not fill their queue

- the potential heuristic of `PlanningSearchSolver` with the landmark rows
  of `PlanningBlock`: their duals enter the bound at left-hand side 0, so
  that it stays a bound when the landmarks change with the state

- the counts of the operators of kStatic and kGroups have no upper bound
  (and their arcs no capacity) when the cost gives none, i.e., with no
  bound on the optimal cost and no soft goal, or for an operator of zero
  cost: the number of states, used until now, spoiled the numerics of the
  Solver of the sub-Blocks of the Lagrangian dual (the network simplex of
  MCFClass reported a bound of 1e7 per variable, and Gurobi, CPLEX and
  HiGHS gave bounds above the optimal cost), and a Lagrangian function
  that is unbounded now gives a "vertical" linearization; the number of
  states is still the big-M of the design rows

- `PlanningSearchSolver` gives its caller the exception of a search that
  fails, e.g., because the memory is exhausted, instead of ending the
  program: detaching the inner `Solver` of the copy of a worker while the
  exception went up threw again, and a worker whose copy failed to load
  its inner `Solver` (e.g., out of memory in a large model) was kept half
  built and rebuilt its `Solver` in its destructor

- the unit test closes the netCDF file of the structure of a
  `PlanningBlock` before removing it, which Windows refuses while the file
  is open

- `FastDownwardSolver` runs the driver with the absolute paths of the
  task, of the plan (`--plan-file`) and of the log instead of changing
  directory, which `cmd.exe` does not do across drives, and without
  escaping the `\` of the paths of Windows; the unit test passes the
  driver the Python interpreter that CMake finds, and when the plan is not
  the optimal one it prints the command and the output of the planner,
  which `FastDownwardSolver` writes in the log with `intLogVerb` > 0

- `FastDownwardSolver` runs the driver again with no time limit when the
  driver cannot set one, as on Windows, where it refuses to run with
  `--overall-time-limit`; `dblMaxTime` is then not enforced
