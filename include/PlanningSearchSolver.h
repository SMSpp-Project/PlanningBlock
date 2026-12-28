/*--------------------------------------------------------------------------*/
/*---------------------- File PlanningSearchSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningSearchSolver, the :Solver of a
 * PlanningBlock that finds an optimal plan by the best-first search A*
 * over the states of the task (or its parallel form HDA*), with the bound
 * of an inner Solver of the PlanningBlock, or a saturated cost
 * partitioning over projections of the task and over Cartesian
 * abstractions of its landmark and goal subtasks, as the heuristic.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PlanningSearchSolver
 #define __PlanningSearchSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PlanningBlock.h"
#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/** @defgroup PlanningSearchSolver_CLASSES Classes in PlanningSearchSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS PlanningSearchSolver -----------------------*/
/*--------------------------------------------------------------------------*/
/// A* over the states of a planning task, with the bound of an inner Solver
/** A PlanningSearchSolver finds an optimal plan of the task of its
 * PlanningBlock, as it is when compute() is called, by A* over its states:
 * a state is the value of each variable, its successors those that the
 * available operators applicable to it lead to [see
 * PlanningBlock::applicable() and PlanningBlock::apply_op()], at their
 * costs, and a goal a state that agrees with the goal of the task. The
 * search is A* (Hart, Nilsson and Raphael, IEEE Trans. SSC 1968) with
 * intMaxThread 1 (the default), HDA* (Kishimoto, Fukunaga and Botea, ICAPS
 * 2009) on intMaxThread workers with intMaxThread > 1, and on as many as
 * there are cores with 0.
 *
 * The heuristic of a state s is the lower bound, rounded up if the costs of
 * the operators are integer, of the inner Solver of a copy of the
 * PlanningBlock [see PlanningBlock::get_configured_copy()] with s as its
 * initial state [see PlanningBlock::chg_init()]: the copy has the
 * structure that the PlanningBlock has when it is made, also if changed
 * after its BlockConfig was applied, and a clone of that BlockConfig, whose
 * other parts its abstract representation reads, and the inner Solver is the
 * Solver of the BlockSolverConfig of the file str_PSS_BSCfg, e.g., the
 * linear program of the optimal cost partitioning over the groups of
 * variables, which goes from a state to the next by the change of the
 * initial state, i.e., it reoptimizes. Each worker of the search has a copy
 * and an inner Solver of its own, and the PlanningBlock itself is never
 * changed; the copy is made with the PlanningBlock read_lock()-ed with the
 * identity of the PlanningSearchSolver [see Solver::id()], unless it owns
 * it already, and std::runtime_error is thrown if it cannot (say, if
 * another entity of the same thread owns it). The copy has no weights [see
 * Block::set_objective_weight()]: that of the PlanningBlock is not seen by
 * a Solver attached to it, and those of its sub-Block, which the
 * PlanningBlock never gives, are not in the task that the search solves,
 * whose costs are those of the operators. A state whose inner Solver finds
 * no plan is a dead end, and one where it returns kLowPrecision (e.g., a
 * bundle method that does not reach its accuracy) takes its lower bound,
 * which is still a bound; the heuristic is computed only for the states
 * the search keeps, where the search can tell them (a deferred heuristic).
 * With no str_PSS_BSCfg (the default) the heuristic is 0, and the search is
 * a uniform-cost one.
 *
 * The initial state enters the relaxation only by the deficits of the nodes of
 * the states [see PlanningBlock::get_state_node()], so that a dual solution
 * \f$ P \f$ of the relaxation in a state \f$ s \f$, of value \f$ v_P \f$, is
 * feasible in any other state \f$ s' \f$ and gives the bound
 * \f[
 *   h_P( s' ) = v_P + \sum_i \bigl( \pi_i( s ) - \pi_i( s' ) \bigr)
 * \f]
 * where \f$ \pi_i( s ) \f$ is the potential of the node of \f$ s \f$ in the
 * \f$ i \f$-th MCFBlock [see MCFBlock::get_pi()], i.e., minus the dual of
 * its flow conservation row, whose right-hand side is the deficit of the
 * node [see RowConstraint for the sign of the duals]: this is a potential
 * heuristic (Pommerening, Helmert, Röger and Seipp, AAAI 2015), computed by
 * a look-up per MCFBlock, and the maximum of \f$ h_P \f$ over the dual
 * solutions kept is a bound as well. intPSSHeur chooses how the heuristic
 * is computed: 0 (the default) by the inner Solver in every state; 1 by
 * the inner Solver in the states the search selects, ordering the others
 * by the maximum of \f$ h_P \f$ until then (a lazy A*, after Tolpin, Beja,
 * Shimony, Felner and Karpas, IJCAI 2013), each solve adding its dual
 * solution; 2 by the maximum of \f$ h_P \f$ alone, the dual solutions
 * being those of the initial state and of intPSSSample states (16 by
 * default) at the end of random walks from it, of a length drawn from the
 * binomial distribution of mean \f$ \lceil h_0 / \bar c \rceil \f$ (Haslum,
 * Botea, Helmert, Bonet and Koenig, AAAI 2007), \f$ h_0 \f$ being the bound
 * of the initial state and \f$ \bar c \f$ the mean cost of the operators. At
 * most intPSSMaxPot dual solutions are kept (32 by default), the first ones,
 * and a dual solution is read from the inner Solver only if it is kept; with
 * intPSSHeur 1 and intPSSLastPot 1 each worker also keeps the last dual
 * solution it has read, whose bound enters the maximum in the states it
 * generates (0, the default, for none). The lazy A* takes the maximum as
 * the heuristic itself, and does not compute the heuristic of the state
 * when it selects it, only when it is provably so, i.e., with no
 * str_PSS_BSCfg, the heuristic being 0. The landmark rows of the PlanningBlock
 * [see PlanningBlock::set_landmark_rows()] enter h_P at their least, i.e.,
 * with left-hand side 0, so that h_P stays a bound when they change with the
 * state. The inner Solver must be a CDASolver that writes the potentials of
 * the nodes [see CDASolver::get_dual_solution()]; in a state where it has
 * no dual solution [see CDASolver::has_dual_solution()] none is kept, and
 * the value of the relaxation is used alone. A dual solution whose
 * bound is greater than the value of the relaxation in a state where it has
 * been computed is an error (the dual solution and the bound of the inner
 * Solver do not agree), so that h_P is never used when it is not a bound.
 *
 * With intPSSDualTables, a bit mask (0, the default, for none), the
 * potentials of a dual solution are replaced by \f$ \pi_i - \bar{d}_i \f$,
 * \f$ \bar{d}_i \f$ being the distances to the sink of the i-th MCFBlock
 * under the reduced costs of the same dual solution [see
 * PlanningBlock::get_dual_distances()], with kStatic and kGroups (the
 * other structures keeping \f$ h_P \f$), so that the bound becomes
 * \f[
 *   h_T( s ) = h_P( s ) + \sum_i \bar{d}_i( n_i( s ) ) \; , \qquad
 *   h_P( s ) \leq h_T( s ) \leq h_{LP}( s ) \; ,
 * \f]
 * at the same cost of a look-up per MCFBlock, a state from whose node some
 * \f$ \bar{d}_i \f$ is infinite being a dead end: bit 0 does it for the
 * dual solutions kept, bit 1 for the last one of intPSSLastPot, at one
 * Dijkstra per MCFBlock each time a dual solution is read. The check of the
 * dual solutions kept against each other's values then applies to
 * \f$ h_T \f$, a bound that exceeds a value being no error if it is that of
 * a table (a table can exceed a lower bound of the inner Solver below the
 * value of its relaxation, e.g., one of a bundle method stopped at a gap):
 * the new dual solution is then not kept. Besides, a dual solution keeps its
 * potentials, i.e., \f$ h_P \f$, if its tables give more than the lower
 * bound of the inner Solver in the state where it has been computed, or if
 * PlanningBlock::get_dual_distances() refuses its reduced costs, i.e., an
 * arc of infinite capacity has one negative beyond the tolerance;
 * get_dual_tables_kept(), get_dual_tables_last() and
 * get_dual_tables_refused() count the tables. \f$ h_T \f$ is
 * consistent if the reduced costs of the arcs are not negative, i.e., the
 * duals of their capacities are 0, and every other row \f$ k \f$ of the
 * operators has \f$ a_{ko} y_k \leq 0 \f$ for every operator \f$ o \f$,
 * \f$ y_k \f$ being its dual in the sign of RowConstraint (as the landmark
 * rows \f$ \geq 1 \f$ have, not necessarily the transport rows), and it
 * need not be otherwise.
 *
 * intPSSHeur 3 computes the heuristic without the inner Solver (str_PSS_BSCfg
 * is not used), as the saturated cost partitioning of Seipp, Keller and
 * Helmert (JAIR 2020) over the projections of the task, on the factored
 * description of the PlanningSASTask.
 * The projections are on the interesting patterns of Pommerening, Röger and
 * Helmert (IJCAI 2013) of at most intPSSSCPSize variables (2 by default),
 * i.e., the sets of variables that the causal graph connects and in which
 * each variable reaches a goal variable by precondition arcs (those of one
 * variable are the goal variables), found by adding one variable at a time;
 * a projection keeps only the abstract states that the image of the initial
 * state reaches, and one whose goal distances are all 0 is left out. The
 * heuristic of a state is the maximum over some orders of the projections of
 * the sums of their goal distances under the saturated costs, a state being
 * a dead end if one of them is infinite. The first order is that of the
 * initial state; each of the other intPSSSCPOrders - 1 (0 by default) is that
 * of a state at the end of a random walk from the initial state (drawn as
 * with intPSSHeur 2, \f$ h_0 \f$ being the heuristic of the first order),
 * and is kept only if it raises the heuristic of one of 1000 states sampled
 * the same way.
 * With intPSSSCPGreedy 1 (the default) the order of a state is the greedy one
 * by the score h / stolen of Seipp, Keller and Helmert, with 0 a random one.
 * The costs are those of the operators if they are integer; real ones are
 * multiplied by the largest 2^k, k >= 0, that keeps the largest of them at
 * most 2^20, and rounded down, the heuristic being divided back by 2^k. No
 * order is added after dblMaxTime seconds.
 *
 * intPSSHeur 4 is the same saturated cost partitioning over Cartesian
 * abstractions in place of the projections, those of the landmark subtasks
 * of Seipp and Helmert (JAIR 2018): one abstraction per fact landmark of
 * the task not true in the initial state [see PlanningFactLandmarks] and
 * one per fact of the goal, each refined by counterexamples towards its
 * fact alone, by CEGAR. They are refined one after the other,
 * from the facts of the latest layer of the relaxed exploration to those of
 * the earliest, each under the costs that the previous ones leave (their
 * saturated cost partitioning), the abstract states of all of them being at
 * most intPSSCartStates (100000 by default), split evenly among those still
 * to be refined, the transitions of each at most intPSSCartTrans (1000000
 * by default), and the time of all of them at most dblPSSCartTime seconds
 * (0, the default, for no limit) and what is left of dblMaxTime; the
 * construction stops after an abstraction in which the initial state is a
 * dead end. An abstraction whose goal distances are all 0 is left out.
 * With intPSSCartInit 1 (the default, as in the landmark subtasks of Seipp
 * and Helmert) the abstraction of a landmark l is refined from the
 * Cartesian set of the states whose value of each variable is one of the
 * facts possibly before l, i.e., reached by the relaxed exploration from
 * the initial state with no operator that achieves l [see
 * PlanningFactLandmarks::possibly_before()], which includes the initial
 * state; with 0, and for the facts of the goal true in the initial state,
 * from the initial state alone. No abstract state is pruned either way.
 * The goal distances of a landmark l that is not a fact of the goal count
 * only on the states whose facts are all possibly before l, the others
 * mapping to one more abstract state, a goal with a self-loop of every
 * operator, so that the saturated costs of the abstraction are \f$ \geq 0
 * \f$: every plan from such a state makes l true, the part of it after l
 * costs \f$ \geq 0 \f$ under them, and the sum over the abstractions is
 * admissible on every state (a plan from a state where l is behind need not
 * make l true again). The orders are then chosen over all of them as with
 * intPSSHeur 3. intPSSHeur 5 puts the projections of intPSSHeur 3 and the
 * Cartesian abstractions of intPSSHeur 4 in one store, each order being
 * over all of them, and the heuristic is the maximum over the orders. With
 * intPSSDeadEnds 1 (the default) and intPSSHeur 3 to 5, the abstract
 * states of the abstractions that reach no abstract goal are the dead ends
 * of the dead-end store, and the search does not generate the states that
 * map to one of them: they are dropped before being stored, instead of
 * being stored as closed nodes; with 0, or another intPSSHeur, the search
 * stores them as closed nodes, by their infinite heuristic.
 *
 * With intPSSMaxSCP 3, 4 or 5 (0, the default, for none) and intPSSHeur 0
 * to 2, the store of the saturated cost partitionings of intPSSHeur 3, 4
 * or 5 (with the same parameters) is built as well, and the heuristic is
 * \f[
 *   h( s ) = \max \bigl( h_{SCP}( s ) , h_{LP}( s ) \bigr)
 * \f]
 * where \f$ h_{SCP} \f$ is the maximum over its orders and \f$ h_{LP} \f$
 * the heuristic of intPSSHeur (the inner Solver, or the potentials alone
 * with 2); the maximum of admissible heuristics is admissible, and A*
 * reopens the states reached by cheaper paths, so that the plan is optimal
 * also where the maximum is not consistent (e.g., with the landmark rows,
 * on at a state only if LM-cut finds them there). A state that an
 * abstraction proves a dead end is one without the inner Solver, and
 * intPSSDeadEnds applies to it as with intPSSHeur 3 to 5. With intPSSHeur
 * 1, the lazy A* stores a state with \f$ h_{SCP} \f$ and the potentials,
 * look-ups, and solves the relaxation only when it selects the state and
 * the look-ups do not already give its heuristic: there is no inner
 * Solver, the state is a dead end, or its value is in the memo below; the
 * relaxation, with its landmark and transport rows, is thus the last step
 * of a cascade of look-ups, as the expensive heuristic of the lazy A* of
 * Tolpin et al. intPSSMaxSCP is ignored with intPSSHeur 3 to 5.
 *
 * Since the state enters the relaxation only by right-hand sides [see
 * PlanningBlock::chg_init()], with intPSSLPMemo k > 0 (0, the default, for
 * none) each worker keeps at most k values of the inner Solver, the first
 * ones, by the key
 * \f[
 *   k( s ) = \bigl( n_L , n_T , ( \nu_i( s ) )_i , ( \ell_l( s ) )_{l < n_L} ,
 *            ( [ s( u_t ) = b_t ] [ s( v_t ) \in S_t ] )_{t < n_T} \bigr)
 * \f]
 * of the node \f$ \nu_i( s ) \f$ of each factor [see
 * PlanningBlock::get_state_node()], of the left-hand side \f$ \ell_l( s )
 * \f$ of each of the \f$ n_L \f$ landmark rows [see
 * PlanningBlock::is_landmark_on()] and of the right-hand side of each of
 * the \f$ n_T \f$ transport rows [see PlanningBlock::get_transport_cuts()],
 * followed by \f$ [ s( v ) = d ] \f$ for each visit row whose right-hand
 * side depends on the state [see PlanningBlock::get_visit_row_fact()];
 * the rows of a copy are only appended, so that \f$ n_L \f$ and \f$ n_T
 * \f$ give its matrix, and a state of a key already met takes its value
 * without a solve (nor a dual solution). With no landmark rows the key
 * needs no change of the copy, and the lazy A* reads it when it generates
 * the state. The memo is not used with intPSSTState, whose rows depend on
 * the state and not on its key, with the copy of the state [see
 * PlanningBlock::set_state_copy()] or with no flows; get_lp_memo_hits()
 * counts the values it gives.
 *
 * The search runs on the PlanningSASTask of the PlanningBlock [see
 * PlanningSASTask.h]: a state is stored packed in words of bits, the
 * operators applicable to it are found by the successor generator, the costs
 * are integers of 64 bits if those of the operators are integer and at most
 * 2^18 (which keeps any g below 2^62), real otherwise, the nodes storing the
 * integer ones in 32 bits (a g or a finite h that does not fit throws
 * std::overflow_error), the OPEN list is a bucket queue of the indices of
 * the nodes (8 bytes an entry) if they are integer and at most 2^10, a heap
 * otherwise, and the sequential A* also keeps the cheapest goal generated
 * and stops as soon as no state in OPEN has a smaller f, which spares the
 * states of the last f layer. With
 * intPSSStubborn 1 (the default) the successors of a state are only those
 * of the applicable operators of a strong stubborn set of it [see
 * PlanningSASTask::strong_stubborn_set()], which keeps an optimal plan; the
 * pruning is given up for the rest of the search if after the first 1000
 * states it has removed less than 20% of their applicable operators. With
 * intPSSStubborn 0 every applicable operator gives a successor.
 *
 * A task with conditional effects [see PlanningBlock] is searched with the
 * same A* and HDA*, its states and successors being those of the
 * PlanningSASTask: the strong stubborn sets are off whatever intPSSStubborn
 * is (their interference assumes that an operator changes only the
 * variables of its unconditional effects), with a line in the log if there
 * is one. The projections of intPSSHeur and intPSSMaxSCP 3 are defined on
 * them, an operator having a transition from an abstract state to each
 * one that the values left by its effects there give (an effect being
 * false, sure or open by its conditions on the pattern), which keeps the
 * cost partitionings admissible; the Cartesian abstractions are not, so
 * that intPSSHeur and intPSSMaxSCP 4 throw std::invalid_argument and 5
 * are the same as 3, with a line in the log if there is one. intPSSHeur 0
 * to 2 use the relaxation of the structure, which kStatic and kGroups
 * define on them [see PlanningBlock].
 *
 * A task with axioms [see PlanningBlock] is searched over the extended
 * states of the PlanningSASTask, the derived variables being a function of
 * the primary ones, so that A* and HDA* return an optimal plan as above;
 * the strong stubborn sets are off whatever intPSSStubborn is (an
 * operator changes the derived facts that its effects support), with a
 * line in the log if there is one. The abstractions of intPSSHeur and
 * intPSSMaxSCP 3 to 5 are built on the primary variables alone, the
 * derived facts being left out of the preconditions and of the goal, which
 * is a relaxation of the task and keeps them admissible (they give 0 if
 * the goal is only derived facts); if a condition of a conditional effect
 * asks a derived variable, which an abstraction cannot leave open, they
 * throw std::invalid_argument. intPSSHeur 0 to 2 use the relaxation of
 * the structure, which kStatic and kGroups define on these tasks too, the
 * derived variables of the states given to its copies at their defaults.
 *
 * With intPSSUBSearch 1 or 2 (0, the default, for none) a satisficing
 * search over the same states, with the same heuristic, gives a plan
 * before A*: with 1 the greedy best-first search, which selects the state
 * of least h, with 2 the one of least g + w h, w being dblPSSUBWeight (2
 * by default), i.e., a weighted A* that does not reopen the states; both
 * evaluate a state only when they select it, the key of a state until
 * then being that of its parent, and the states that they select after
 * dblPSSUBTime seconds (0, the default, for no limit but dblMaxTime) are
 * dead ends to them alone. If it finds a plan, of cost U, A* (or HDA*)
 * searches below U: it drops the states of g + h >= U (with real costs,
 * less a relative slack of U) and the successors of g >= U before their
 * heuristic is computed, and either returns an optimal plan cheaper than
 * U or proves that none is, in which case the plan of cost U is optimal,
 * compute() returns kOK with it and get_lb() = get_ub() = U. A* thus
 * never expands the states of f = U, and none at all if h is at least U
 * in the initial state. get_ub_phase_cost() gives U (+infinity if no plan
 * has been found), get_ub_phase_time(), get_ub_phase_expanded() and
 * get_ub_phase_evaluations() the seconds, the states expanded and the
 * evaluations of the heuristic of the satisficing search, which
 * get_elapsed_iterations() and get_evaluations() include.
 *
 * With intPSSTRounds k > 0 (0, the default, for none) and intPSSHeur 0 to
 * 2, before the search the relaxation of the initial state is solved at
 * most k times, each time adding the transport rows that its operator
 * counts violate [see PlanningBlock::separate_transport_rows()], until none
 * is; the rows hold in every state, and every copy of the workers has
 * them, so that the relaxation is the same for all. With intPSSTState
 * k > 0 (0, the default, for none) the same is done in every state whose
 * relaxation is solved, at most k more times, the rows going only into
 * the copy of the worker: the heuristic stays a bound, but it depends on
 * the states evaluated before and need not be consistent, and the dual
 * solutions of different workers are no longer checked against each
 * other's values. get_transport_rows_root() and get_transport_rows_state()
 * count the rows of the two.
 *
 * With dblMaxTime, after that many seconds every new state is a dead end,
 * the search ends, and compute() returns kStopTime; intMaxIter bounds the
 * number of states stored (in each worker for HDA*, and in the
 * satisficing search too), CLOSED being sized for that many at the start,
 * and compute() returns kStopIter when it is reached (there is no bound
 * with Inf< int >(), the default of Solver, or 0); in both cases the
 * plan of the satisficing search, if any, is kept, get_ub() being its
 * cost. get_bytes_nodes(), get_bytes_closed() and get_bytes_open() give
 * the memory of the nodes, of CLOSED and of OPEN at its largest, in the
 * search that took the most. compute()
 * returns kOK with an optimal plan [see get_plan()], get_lb() and get_ub()
 * its cost, and kInfeasible if there is none; get_var_solution() writes the
 * plan into the Variable of the structure of the PlanningBlock, if it has
 * one [see PlanningBlock::set_plan_solution()].
 *
 * With the budgets of the operators [see
 * PlanningBlock::set_operator_budgets()], a state of the search is a state
 * of the task and the number of times each operator of finite budget has
 * been applied, packed in words after those of the state, and an operator
 * that has reached its budget is not applied: the search finds the optimal
 * plans within the budgets, and the duplicates are those of the same state
 * and the same counts. The strong stubborn sets are then off, and the
 * inner Solver is that of a copy of the PlanningBlock with its budgets,
 * which bound the counts from every state too. With intPSSFrontier 1 (0,
 * the default, for none) the search records the operators applicable to
 * the state of a task of an expanded node and blocked by their budgets,
 * and if it ends with no plan, having expanded every state reachable within
 * the budgets (compute() returns kInfeasible), get_blocked_operators()
 * gives them: a plan of the task without the budgets applies some of them
 * more times than its budget. The copy has then no budgets, so that the
 * heuristic only orders the states and a state is not expanded only if no
 * plan of the task reaches the goal from it, whatever the budgets; if the
 * BlockConfig of the copy has a bound \f$ \bar C \f$ on the optimal cost
 * [see PlanningBlock::set_structure()], a state is not expanded also if
 * no plan of cost at most \f$ \bar C \f$ goes on from it, and the
 * guarantee holds only for the plans of cost at most \f$ \bar C \f$.
 * The task of the search has only the operators available [see
 * PlanningBlock::close_ops()]: one closed is never blocked, hence the
 * guarantee is for the plans of the operators available, and an operator
 * that is to be part of the conflict must be closed by a budget of 0. */

class PlanningSearchSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// the int parameters of the PlanningSearchSolver
 enum int_par_type_PSS {
  intPSSHeur = intLastAlgPar ,  ///< how the heuristic is computed
  intPSSMaxPot ,                ///< the most dual solutions kept
  intPSSSample ,                ///< the states sampled with intPSSHeur 2
  intPSSStubborn ,              ///< whether the strong stubborn sets prune
  intPSSSCPSize ,               ///< the most variables of a pattern
  intPSSSCPOrders ,             ///< the orders of the cost partitioning
  intPSSSCPGreedy ,             ///< greedy (1) or random (0) orders
  intPSSCartStates ,            ///< the most Cartesian abstract states
  intPSSCartTrans ,             ///< the most transitions of each one
  intPSSCartInit ,              ///< the initial states of the landmarks
  intPSSDeadEnds ,              ///< whether the dead ends are not generated
  intPSSLastPot ,               ///< whether the last dual solution is kept
  intPSSUBSearch ,              ///< the satisficing search of the bound
  intPSSTRounds ,               ///< the rounds of transport rows at s_0
  intPSSTState ,                ///< those in every state
  intPSSDualTables ,            ///< the tables of the dual solutions
  intPSSMaxSCP ,                ///< the cost partitioning maxed with h
  intPSSLPMemo ,                ///< the values of the relaxation memoized
  intPSSFrontier ,              ///< whether the blocked operators are kept
                                ///< (of the operators available, and of
                                ///< the plans of cost at most the bound
                                ///< of the copy, if any)
  intLastAlgParPSS              ///< first new int parameter of derived
                                ///< classes
  };

 /// the string parameters of the PlanningSearchSolver
 enum str_par_type_PSS {
  str_PSS_BSCfg = strLastAlgPar ,  ///< BlockSolverConfig of the heuristic
  strLastAlgParPSS                 ///< first new string parameter of
                                   ///< derived classes
  };

 /// the double parameters of the PlanningSearchSolver
 enum dbl_par_type_PSS {
  dblPSSCartTime = dblLastAlgPar ,  ///< the seconds of the Cartesian ones
  dblPSSUBTime ,                    ///< the seconds of intPSSUBSearch
  dblPSSUBWeight ,                  ///< the weight of intPSSUBSearch 2
  dblLastAlgParPSS                  ///< first new double parameter of
                                    ///< derived classes
  };

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor, does nothing
 PlanningSearchSolver( void ) = default;

 /// destructor, does nothing
 ~PlanningSearchSolver() override = default;

/*-------------------------- MANAGING THE Block ----------------------------*/
 /// sets the PlanningBlock, which must be one
 void set_Block( Block * block ) override;

/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/

 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastAlgParPSS ) );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastAlgParPSS ) );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastAlgParPSS ) );
  }

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// searches an optimal plan [see the class comments]
 /** The PlanningBlock is read_lock()-ed for the whole call, unless the
  * identity of the Solver owns it already [see Block::is_owned_by()]:
  * kBlockLocked is returned if it cannot be. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/

 [[nodiscard]] OFValue get_lb( void ) override { return( f_lb ); }

 [[nodiscard]] OFValue get_ub( void ) override { return( f_ub ); }

 [[nodiscard]] bool has_var_solution( void ) override {
  return( f_ub < Inf< OFValue >() );
  }

 /// writes the plan into the Variable of the structure, if any
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the plan found by the last compute(), the indices of the operators
 [[nodiscard]] const std::vector< Block::Index > & get_plan( void ) const {
  return( v_plan );
  }

 /// the operators blocked by their budgets [see intPSSFrontier]
 /** The operators of the PlanningBlock, by increasing index, applicable to
  * the state of the task of a node expanded by the last compute() and not
  * applied there because they had reached their budget [see
  * PlanningBlock::set_operator_budgets()]; empty unless intPSSFrontier is
  * 1 and compute() returned kInfeasible, in which case every plan of the
  * task without the budgets applies one of them more times than its
  * budget; every plan of the operators available [see
  * PlanningBlock::close_ops()], an operator closed being never blocked,
  * and, with a bound \f$ \bar C \f$ on the optimal cost in the
  * BlockConfig of the copy of the heuristic, every plan of cost at most
  * \f$ \bar C \f$ [see intPSSFrontier]. */
 [[nodiscard]] const std::vector< Block::Index > & get_blocked_operators(
							     void ) const {
  return( v_blocked );
  }

 /// the states expanded by the last compute()
 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( long( f_expanded ) );
  }

 /// the evaluations of the heuristic by the last compute()
 [[nodiscard]] std::uint64_t get_evaluations( void ) const {
  return( f_evaluated );
  }

 /// the bytes of the nodes stored by the last compute(), in all workers
 [[nodiscard]] std::size_t get_bytes_nodes( void ) const {
  return( f_bnodes );
  }

 /// the bytes of the places of CLOSED of the last compute()
 [[nodiscard]] std::size_t get_bytes_closed( void ) const {
  return( f_bclosed );
  }

 /// the bytes of the entries of OPEN of the last compute(), at its largest
 [[nodiscard]] std::size_t get_bytes_open( void ) const {
  return( f_bopen );
  }

 /// the cost of the plan of the satisficing search of the last compute(),
 /// +infinity if none [see intPSSUBSearch]
 [[nodiscard]] OFValue get_ub_phase_cost( void ) const {
  return( f_ubcost );
  }

 /// the seconds of the satisficing search of the last compute()
 [[nodiscard]] double get_ub_phase_time( void ) const { return( f_ubsecs ); }

 /// the states expanded by the satisficing search of the last compute()
 [[nodiscard]] std::uint64_t get_ub_phase_expanded( void ) const {
  return( f_ubexpanded );
  }

 /// the evaluations of h by the satisficing search of the last compute()
 [[nodiscard]] std::uint64_t get_ub_phase_evaluations( void ) const {
  return( f_ubevaluated );
  }

 /// the dual solutions kept as tables by the last compute() [see
 /// intPSSDualTables]
 [[nodiscard]] std::uint64_t get_dual_tables_kept( void ) const {
  return( f_tkept );
  }

 /// the times the last dual solution became its tables in the last
 /// compute(), with bit 1 of intPSSDualTables
 [[nodiscard]] std::uint64_t get_dual_tables_last( void ) const {
  return( f_tlast );
  }

 /// the tables refused by the last compute(): those above the bound of
 /// their own state, those whose reduced costs are refused, and those not
 /// kept since they disagree with the dual solutions kept
 [[nodiscard]] std::uint64_t get_dual_tables_refused( void ) const {
  return( f_trefused );
  }

 /// the transport rows found at the initial state [see intPSSTRounds]
 [[nodiscard]] std::size_t get_transport_rows_root( void ) const {
  return( f_trowsroot );
  }

 /// the transport rows found in the other states, by all the workers [see
 /// intPSSTState]
 [[nodiscard]] std::uint64_t get_transport_rows_state( void ) const {
  return( f_trowsstate );
  }

 /// the values of the inner Solver given by the memo of intPSSLPMemo, by
 /// all the workers, in get_evaluations() if at a selection
 [[nodiscard]] std::uint64_t get_lp_memo_hits( void ) const {
  return( f_memohits );
  }

/*-------------------------- HANDLING Modification -------------------------*/
 /// none is kept: compute() reads the PlanningBlock as it is then
 void add_Modification( sp_Mod & mod ) override {}

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
 protected:

 PlanningBlock * f_pb = nullptr;         ///< the PlanningBlock

 std::string f_bscfg;                    ///< str_PSS_BSCfg
 double f_maxtime = Inf< double >();     ///< dblMaxTime
 int f_maxiter = Inf< int >();           ///< intMaxIter, none if Inf or 0
 int f_maxthread = 1;                    ///< intMaxThread
 int f_heur = 0;                         ///< intPSSHeur
 int f_maxpot = 32;                      ///< intPSSMaxPot
 int f_sample = 16;                      ///< intPSSSample
 int f_stubborn = 1;                     ///< intPSSStubborn
 int f_scpsize = 2;                      ///< intPSSSCPSize
 int f_scporders = 1;                    ///< intPSSSCPOrders
 int f_scpgreedy = 1;                    ///< intPSSSCPGreedy
 int f_cartstates = 100000;              ///< intPSSCartStates
 int f_carttrans = 1000000;              ///< intPSSCartTrans
 int f_cartinit = 1;                     ///< intPSSCartInit
 int f_deadends = 1;                     ///< intPSSDeadEnds
 int f_lastpot = 0;                      ///< intPSSLastPot
 int f_ubsearch = 0;                     ///< intPSSUBSearch
 int f_troots = 0;                       ///< intPSSTRounds
 int f_tstate = 0;                       ///< intPSSTState
 int f_dualtables = 0;                   ///< intPSSDualTables
 int f_maxscp = 0;                       ///< intPSSMaxSCP
 int f_lpmemo = 0;                       ///< intPSSLPMemo
 int f_frontier = 0;                     ///< intPSSFrontier
 std::uint64_t f_memohits = 0;           ///< get_lp_memo_hits()
 std::size_t f_trowsroot = 0;            ///< get_transport_rows_root()
 std::uint64_t f_trowsstate = 0;         ///< get_transport_rows_state()
 std::uint64_t f_tkept = 0;              ///< get_dual_tables_kept()
 std::uint64_t f_tlast = 0;              ///< get_dual_tables_last()
 std::uint64_t f_trefused = 0;           ///< get_dual_tables_refused()
 double f_carttime = 0;                  ///< dblPSSCartTime, 0 = no limit
 double f_ubtime = 0;                    ///< dblPSSUBTime, 0 = no limit
 double f_ubweight = 2;                  ///< dblPSSUBWeight

 std::vector< Block::Index > v_plan;     ///< the plan found
 std::vector< Block::Index > v_blocked;  ///< get_blocked_operators()
 OFValue f_lb = -Inf< OFValue >();       ///< the lower bound
 OFValue f_ub = Inf< OFValue >();        ///< the cost of the plan
 std::uint64_t f_expanded = 0;           ///< the states expanded
 std::uint64_t f_evaluated = 0;          ///< the evaluations of h
 std::size_t f_bnodes = 0;               ///< the bytes of the nodes
 std::size_t f_bclosed = 0;              ///< those of CLOSED
 std::size_t f_bopen = 0;                ///< those of OPEN
 OFValue f_ubcost = Inf< OFValue >();    ///< the plan of intPSSUBSearch
 double f_ubsecs = 0;                    ///< its seconds
 std::uint64_t f_ubexpanded = 0;         ///< its states expanded
 std::uint64_t f_ubevaluated = 0;        ///< its evaluations of h

/*------------------------ PRIVATE PART OF THE CLASS -----------------------*/
 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( PlanningSearchSolver ) )

/** @} end( group( PlanningSearchSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningSearchSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File PlanningSearchSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
