/*--------------------------------------------------------------------------*/
/*-------------------------- File PlanningBlock.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningBlock, which implements the Block
 * concept [see Block.h] for a classical planning task in the finite-domain
 * (SAS+) representation, and builds out of it the trees of sub-Block that
 * LagrangianDualSolver and BendersDecompositionSolver decompose: one
 * MCFBlock per state variable, or per group of them, with the flow on its
 * transition graph, either with no time index or expanded over a
 * horizon.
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

#ifndef __PlanningBlock
 #define __PlanningBlock
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "MCFBlock.h"

#include "Change.h"

#include "PolyhedralFunctionBlock.h"

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "OneVarConstraint.h"

#include <algorithm>

#include <array>

#include <compare>

#include <list>

#include <map>

#include <memory>

#include <set>

#include <stdexcept>

#include <string>

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup PlanningBlock_CLASSES Classes in PlanningBlock.h
 *  @{ */

class PlanningLMCut;  // the LM-cut heuristic [see PlanningLandmarks.h]
class PlanningH2;     // the h^2 mutexes [see PlanningMutexes.h]

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS PlanningBlock ---------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a Block for a classical planning task in the finite-domain representation
/** The PlanningBlock class implements the Block concept [see Block.h] for a
 * classical planning task \f$ \Pi = ( V , O , s_0 , G , c ) \f$ in the
 * finite-domain (SAS+) representation: each state variable \f$ v \in V \f$
 * has the finite domain \f$ D_v = \{ 0 , \ldots , |D_v| - 1 \} \f$,
 * \f$ s_0 \f$ gives a value to each of them, the goal \f$ G \f$ to some, and
 * each operator \f$ o \in O \f$ has its prevail conditions (pairs
 * \f$ ( w , d ) \f$, with \f$ w \f$ not changed by \f$ o \f$), its effects
 * (triples \f$ ( v , p , q ) \f$, setting \f$ v \f$ to \f$ q \f$ and
 * requiring the value \f$ p \f$ before, or any value if \f$ p = -1 \f$) and
 * its cost \f$ c( o ) \geq 0 \f$. An effect may be conditional, i.e., have
 * a partial assignment \f$ C_e \f$ (its conditions, empty for an
 * unconditional effect): it fires in the state \f$ s \f$ where \f$ o \f$
 * is applied if \f$ s \f$ agrees with \f$ C_e \f$, all the conditions
 * being read in \f$ s \f$, before any change. The precondition
 * \f$ pre( o ) \f$ is the set of the prevail conditions and of the values
 * \f$ p \neq -1 \f$ of all the effects, conditional ones included; in the
 * successor \f$ s' \f$, \f$ s'[ v ] \f$ is the new value of the last
 * effect on \f$ v \f$ that fires, in the order of the effects of
 * \f$ o \f$, and \f$ s[ v ] \f$ if none does (the format does not say
 * what two effects on \f$ v \f$ that fire together with different values
 * give; two unconditional ones are refused, and so is a prevail condition
 * on a variable of a conditional effect). A plan is a sequence of
 * operators leading from \f$ s_0 \f$ to a state that agrees with
 * \f$ G \f$, and its cost, the sum of those of its operators, is to be
 * minimized. The task is load()-ed from the file output.sas that the
 * translator of Fast Downward writes out of a PDDL task.
 *
 * A variable may be derived, i.e., have an axiom layer
 * \f$ \lambda( w ) \geq 0 \f$ (-1 for the primary variables, which are the
 * state proper) [see get_layer()], and then its value is a function of
 * the primary ones, given by the axioms (rules) \f$ r = ( B_r , w_r , q_r )
 * \f$, each setting the derived \f$ w_r \f$ to \f$ q_r \f$ when the
 * partial assignment \f$ B_r \f$ (its body) holds [see Axiom]. The
 * extended state \f$ \hat s \f$ of a state \f$ s \f$ is \f$ s \f$ with each
 * derived variable at its default value \f$ \delta( w ) \f$, its value in
 * \f$ s_0 \f$, and then, layer by layer from 0, the rules whose head is of
 * the layer applied until none changes anything [see evaluate_axioms()];
 * a body may ask a derived variable of a lower layer for any value, its
 * default included (negation by failure), and one of its own layer only
 * for a value other than the default, so that each layer is a monotone
 * fixed point over those below, independent of the order of the rules
 * (the stratified semantics of Thi\'ebaux, Hoffmann and Nebel, AIJ 2005).
 * Operator \f$ o \f$ is applicable in \f$ s \f$ if \f$ \hat s \f$
 * satisfies \f$ pre( o ) \f$, derived facts included, the conditions of
 * its effects are read in \f$ \hat s \f$, and \f$ s \f$ is a goal state
 * if \f$ \hat s \f$ agrees with \f$ G \f$; no effect is on a derived
 * variable, and all the rules of one give it the same value. The derived
 * variables keep their index in the file, and the states of applicable(),
 * apply_op() and is_goal() are extended ones.
 *
 * Which tree of sub-Block the PlanningBlock has, if any, is chosen by
 * set_structure() [see structure_type]. All the trees but that of kStar
 * have the shape that LagrangianDualSolver requires: the father has no
 * Variable and an empty Objective (which a LagBFunction wants in its inner
 * Block, e.g., in a scenario of a TwoStageStochasticBlock), and its
 * Constraint, all linear, are the rows
 * linking the sub-Block; that of kStar has the shape that
 * BendersDecompositionSolver requires. In all of them the domain transition
 * graph of \f$ v \f$ has the nodes \f$ D_v \f$ and a sink \f$ \tau_v \f$;
 * operator \f$ o \f$ changing \f$ v \f$ from \f$ p \f$ to \f$ q \f$ is the
 * arc \f$ ( p , q ) \f$ (all the arcs \f$ ( d , q ) \f$ with
 * \f$ d \neq q \f$ if \f$ p = -1 \f$), and the arcs into \f$ \tau_v \f$
 * come from every value, those from the values other than \f$ G( v ) \f$
 * being closed if \f$ v \f$ is in the goal (so that changing the goal opens
 * and closes arcs, and changing the initial state moves the supply; see
 * chg_goal() and chg_init()). A plan induces in it a unit flow from
 * \f$ s_0( v ) \f$ to \f$ \tau_v \f$, i.e., an MCFBlock with a unit of
 * supply and one of demand and zero costs.
 *
 * - kStatic: one MCFBlock per variable on its domain transition graph, and
 *   one AbstractBlock with the counts \f$ Y_o \geq 0 \f$ of the operators,
 *   integer, with costs \f$ c( o ) \f$ and the upper bounds
 *   \f$ Y_o \leq U_o \f$; the father has the rows
 *   \f$ \sum_{ a \in A_v( o ) } f^v_a = Y_o \f$ for each operator \f$ o \f$
 *   and variable \f$ v \f$ it changes, \f$ A_v( o ) \f$ being the arcs of
 *   \f$ o \f$ in the graph of \f$ v \f$ (the row is \f$ \leq \f$ if
 *   \f$ o \f$ sets \f$ v \f$ whatever its value, since then \f$ o \f$ may
 *   also leave \f$ v \f$ as it is). Its continuous relaxation is the
 *   state equation heuristic, which ignores the order of the operators and
 *   their prevail conditions [see kGroups for the conditional effects].
 *   With the bound \f$ \bar{C} \f$ on the cost of an optimal plan given to
 *   set_structure(), or, with a soft goal of penalty \f$ p \f$ [see
 *   set_goal_penalty()], \f$ \bar{C} = p \f$ times the number of factors
 *   (the cost of the empty plan at most),
 *   \f$ U_o = \lfloor \bar{C} / c( o ) \rfloor \f$ if \f$ c( o ) > 0 \f$,
 *   and \f$ U_o = +\infty \f$ otherwise; without either, there is no bound
 *   on any operator. Some optimal plan satisfies the bound, since its cost
 *   is at most \f$ \bar{C} \f$, and the same \f$ U_o \f$ is the capacity
 *   of the arcs of \f$ o \f$. At the multipliers that are not a cost
 *   partitioning the Lagrangian function of the father may then be
 *   unbounded, and the Solver of a sub-Block gives a direction instead of a
 *   solution, i.e., a "vertical" linearization [see LagBFunction]; the
 *   number of states, the bound that every operator has since an optimal
 *   plan need not visit a state twice, is so large that it spoils the
 *   numerics of the Solver of the sub-Blocks, and it is only the big-M of
 *   the design rows [see set_design_costs()].
 *
 * - kTimeExpanded: for the horizon \f$ T \f$ given to set_structure(), one
 *   MCFBlock per variable on its domain transition graph expanded over the
 *   steps \f$ 0 , \ldots , T \f$, with the arcs of the operators between
 *   two consecutive steps, an arc keeping each value from a step to the
 *   next, and the arcs into \f$ \tau_v \f$ from the step \f$ T \f$; and one
 *   AbstractBlock with the binary \f$ x_{o,t} \f$, \f$ t < T \f$, with costs
 *   \f$ c( o ) \f$ and the rows \f$ \sum_o x_{o,t} \leq 1 \f$. The father has
 *   the rows \f$ \sum_{ a \in A_v( o , t ) } f^v_a = x_{o,t} \f$ and, for a
 *   prevail condition \f$ ( w , d ) \f$ of \f$ o \f$, the rows
 *   \f$ x_{o,t} \leq f^w_{ (d,t) , (d,t+1) } \f$; if \f$ o \f$ sets
 *   \f$ v \f$ whatever its value, its arcs come from every value, the one
 *   it sets included, next to the arc keeping it. An integer solution is a
 *   plan of at most \f$ T \f$ steps [see get_plan()]. This is the
 *   formulation of van den Briel, Vossen and Kambhampati (JAIR 2008) for
 *   sequential plans.
 *
 * - kGroups: as kStatic, but with one MCFBlock per group \f$ P \f$ of
 *   variables [see set_variable_groups()] on the transition graph of the
 *   projection of the task on \f$ P \f$, whose nodes are the assignments to
 *   \f$ P \f$ and whose arcs are the operators that change some variable
 *   of \f$ P \f$, from each node where their prevail conditions and
 *   effects on \f$ P \f$ allow them to the node they lead to (the row of
 *   \f$ o \f$ is \f$ \leq \f$ if \f$ o \f$ may leave the node as it is).
 *   The groups may overlap, and with all of them of one variable this is
 *   kStatic. Its continuous relaxation, and hence the Lagrangian dual of
 *   the father, gives the optimal cost partitioning over the projections on
 *   the groups (Pommerening et al., ICAPS 2019), which is usually stronger
 *   than that over single variables; by default, the groups are the pairs
 *   of variables that some operator links, one changing and the other
 *   changed or read, and the variables in no pair alone.
 *
 *   With conditional effects (in kStatic too, its groups being single
 *   variables), at a node \f$ n \f$ where \f$ o \f$ can be applied an
 *   effect on a variable of \f$ P \f$ is false (a condition disagrees with
 *   \f$ n \f$ or with \f$ pre( o ) \f$), sure (every condition agrees with
 *   \f$ n \f$ or is in \f$ pre( o ) \f$) or open (otherwise); the possible
 *   values \f$ Q_v( n , o ) \f$ of \f$ v \in P \f$ after \f$ o \f$ are that
 *   of the last sure effect on \f$ v \f$ (or \f$ n[ v ] \f$ if there is
 *   none) and those of the open ones after it, and \f$ o \f$ has an arc
 *   from \f$ n \f$ to every other node of the product of the
 *   \f$ Q_v( n , o ) \f$, its row being \f$ \leq \f$ if the product of
 *   some node contains the node itself. The projection of a plan is still a
 *   path of the graph, one arc per application of \f$ o \f$ that changes
 *   \f$ P \f$, so that the relaxation stays a lower bound, weaker since two
 *   open effects may not fire together; the default groups and the
 *   systematic ones link the variables of the conditions to that of their
 *   effect, so that a group with both makes the effect sure or false.
 *
 *   With axioms, only the flows of the primary variables carry the
 *   operators: a derived variable is in no group, and in kStatic (and in
 *   kTimeExpanded) it keeps its factor, so that the factor of index v is
 *   that of variable v [see get_flow()], but its graph has no arc of an
 *   operator, the flow staying at its default; the prevail conditions on
 *   derived variables are ignored (as all those of kStatic, and in kGroups
 *   those outside the group), the conditions on them are never sure, and
 *   the derived facts of the goal are dropped. Each of
 *   these drops a constraint of the task, so that the relaxation stays a
 *   lower bound (0 if the goal is a single derived fact).
 *
 *   kTimeExpanded throws std::invalid_argument on a task with conditional
 *   effects, whose exact model over a horizon would need a binary Variable
 *   per firing of an effect, and on a task where a prevail condition, a
 *   condition of an effect or the goal asks a derived variable, which that
 *   model does not see; the derived variables that nothing asks have the
 *   flow of a variable that no operator changes.
 *
 * - kStar: the flows of kTimeExpanded over the horizon \f$ T \f$, for the
 *   star topology of Gnad and Hoffmann (AIJ 2018): the variables are split
 *   into a center [see set_star_center()] and leaves, and the plans are
 *   those that apply at each step at most one operator per factor (the
 *   center, or a leaf), which can be applied in any order. An operator that
 *   changes the variable of one leaf alone, and reads only it and the
 *   center, belongs to that leaf, and the others to the master. The first
 *   sub-Block is an AbstractBlock with the MCFBlock of the center, and the
 *   PlanningBlock has the binary \f$ x_{o,t} \f$ of the operators of the
 *   master, with their costs as its Objective, the copies of the values of
 *   the center that the operators of the leaves read, and the rows of
 *   kTimeExpanded that involve these alone, one row
 *   \f$ \sum_o x_{o,t} \leq 1 \f$ per step being over the operators of
 *   the master that change the center or nothing. Each of the other
 *   sub-Block is the AbstractBlock of a leaf, with its MCFBlock, the
 *   \f$ x_{o,t} \f$ of its operators, continuous, with their costs as its
 *   Objective, and the rows of kTimeExpanded that involve its flow or its
 *   operators, which are linear in the Variable of the PlanningBlock. This
 *   is the shape of BendersDecompositionSolver with the master in position
 *   0 (vintMasterBlock = { 0 }): given an integer master, each leaf is a
 *   flow with some arcs closed, whose continuous relaxation has an integer
 *   solution, and hence the cuts of its linear dual are exact. By default,
 *   the center is a vertex cover of the pairs of variables that some
 *   operator links, so that no operator touches two leaves. As
 *   kTimeExpanded, it throws std::invalid_argument on a task with
 *   conditional effects or with a derived variable that something asks.
 *
 * - kChoose: kStatic or kGroups, chosen when the structure is set by a
 *   measurable rule [see set_structure()], kGroups when its continuous
 *   relaxation at \f$ s_0 \f$ is well above that of kStatic and cheap;
 *   get_structure_type() then returns the one chosen.
 *
 * With the landmark rows [see set_landmark_rows()], kStatic and kGroups
 * have in the AbstractBlock of the operators the dynamic rows
 * \f$ \sum_{ o \in L } Y_o \geq 1 \f$, one for each disjunctive action
 * landmark \f$ L \f$ that the LM-cut heuristic finds at the initial state
 * [see PlanningLMCut], i.e., the operator-counting constraints of the
 * landmarks of Pommerening, R\"oger, Helmert and Bonet (ICAPS 2014), which
 * the state equation ignores; they follow the initial state, the goal, the
 * costs and the availability of the operators: a row whose set is no
 * longer a landmark stays, with left-hand side 0, and only a set never met
 * before adds a row [see chg_init()].
 *
 * They can also have there the transport rows [see
 * separate_transport_rows() and add_transport_rows()], which say that a
 * variable whose value every producer of a fact fixes must move from where
 * the fact is produced to where it is consumed; a Solver separates them
 * from the operator counts of a relaxation, and only their right-hand side
 * follows the initial state.
 *
 * With the visit rows [see set_visit_rows()], kStatic and kGroups have in
 * the AbstractBlock of the operators a binary \f$ y_{v,d} \f$ for each
 * prevail condition \f$ ( v , d ) \f$ of some operator (an effect that sets
 * the value it requires included), and the rows
 * \f[
 *  y_{v,d} \leq [ s( v ) = d ] + \sum_{ o \in E( v , d ) } Y_o \;, \qquad
 *  Y_o \leq U_o \, y_{v,d}
 * \f]
 * the second for each operator \f$ o \f$ with that prevail condition,
 * \f$ E( v , d ) \f$ being the operators with an effect
 * \f$ ( v , p , d ) \f$, \f$ p \neq d \f$, and \f$ s \f$ the initial state:
 * an operator applied needs the values of its prevail conditions visited.
 * An effect with \f$ p = -1 \f$ is in \f$ E( v , d ) \f$, its count
 * bounding its entries into \f$ d \f$ from above, and the second row is
 * inactive (right-hand side \f$ +\infty \f$) while \f$ U_o = +\infty \f$.
 * A variable \f$ u \f$ is a no-revisit one if all its effects have
 * \f$ p \geq 0 \f$ and either its domain transition graph is acyclic or it
 * is a leaf (no operator has a prevail condition on it, and every operator
 * that changes it changes nothing else); it has the rows
 * \f$ \sum_{ o \in E( u , b ) } Y_o \leq 1 - [ s( u ) = b ] \f$, and the
 * operators \f$ g( u , b ) \f$ with the prevail condition
 * \f$ ( v , d ) \f$ that change \f$ u \f$ from \f$ b \f$ have the row
 * \f$ \sum_{ o \in g( u , b ) } Y_o \leq y_{v,d} \f$ in place of their
 * second rows. If, besides, every operator that sets \f$ u \f$ to \f$ b \f$
 * either requires \f$ v \f$ at a value other than \f$ d \f$ or changes
 * \f$ u \f$ from \f$ c \f$, the operators \f$ g( u , b , c ) \f$ of
 * \f$ g( u , b ) \f$ that set \f$ u \f$ to \f$ c \f$ have the re-entry rows
 * \f[
 *  \bar{y}_{v,d} \leq \sum_{ o \in E( v , d ) } Y_o \;, \qquad
 *  \sum_{ o \in g( u , b , c ) } Y_o \leq \bar{y}_{v,d} + [ s( u ) = b ]
 * \f]
 * with one more binary \f$ \bar{y}_{v,d} \f$: if \f$ u \f$ does not start
 * at \f$ b \f$, the last operator that sets it to \f$ b \f$ before one of
 * \f$ g( u , b , c ) \f$ leaves \f$ v \f$ away from \f$ d \f$, since
 * \f$ u \f$ does not go back to \f$ c \f$, and \f$ v \f$ enters \f$ d \f$
 * after it. The rows of the acyclic variables hold for every plan, and
 * those of the leaves for some optimal plan, since cutting the loops of a
 * leaf out of a plan leaves a plan, no more costly and within the budgets;
 * the relaxation is thus at most the cost of that plan, i.e., an admissible
 * heuristic in every state. Only the right-hand sides depend on \f$ s \f$,
 * and they follow it [see chg_init()].
 *
 * With the operator budgets \f$ b_o \f$ [see set_operator_budgets()], a
 * plan applies each operator \f$ o \f$ at most \f$ b_o \f$ times
 * (\f$ b_o = +\infty \f$ by default), and kStatic and kGroups have
 * \f$ U_o = \min\{ \lfloor \bar{C} / c( o ) \rfloor , b_o \} \f$, also
 * without \f$ \bar{C} \f$, in the bound of the count, in the capacities of
 * the arcs and in the big-M of the design and visit rows; an operator of
 * budget 0 has its count fixed to 0 and its arcs of capacity 0. The
 * structures over a horizon have no budgets: building one with a finite
 * budget throws std::invalid_argument.
 *
 * With the pruning by the h^2 mutexes [see prune_task()], the operators
 * that no plan from \f$ s_0 \f$ can use are removed from the task before the
 * structure is built [see PlanningH2]. With the disambiguation by the same
 * mutexes [see set_structure()], the graphs of kStatic and kGroups also
 * lose the arcs that no relevant state can use, as Fi\v{s}er, Hor\v{c}\'ik
 * and Komenda (ICAPS 2020) do for the potential heuristics: an arc of
 * \f$ o \f$ from a node with a fact mutex with a precondition of \f$ o \f$
 * (e.g., the arcs \f$ ( d , q ) \f$ of an effect \f$ ( v , -1 , q ) \f$
 * whose \f$ ( v , d ) \f$ is mutex with \f$ pre( o ) \f$), an arc into a
 * node with a fact mutex with a fact true after \f$ o \f$, and the arc into
 * the sink from a node with a fact mutex with a fact of the goal. Every
 * plan from a state reachable from \f$ s_0 \f$ that can reach the goal
 * visits only such states, hence uses none of these arcs: the relaxation
 * stays a lower bound on the optimal cost from them, and is at least as
 * high as without the disambiguation.
 *
 * With the pair rows [see generate_dynamic_constraints()], kStatic and
 * kGroups have in the AbstractBlock of the operators the dynamic rows
 * \f[
 *  \sum_o c'_o Y_o \geq d_g^{c'}( n_g( s ) )
 * \f]
 * where \f$ g \f$ is a group of variables that is not a factor (by default
 * one of the default groups of kGroups), \f$ c' \f$ a cost function on the
 * operators, \f$ d_g^{c'}( n ) \f$ the distance from node \f$ n \f$ to the
 * sink in the graph of \f$ g \f$ under \f$ c' \f$ and \f$ n_g( s ) \f$ the
 * node of the initial state \f$ s \f$: a plan from \f$ s \f$ is a path of
 * that graph of cost \f$ c'^\top Y \f$. By Farkas' lemma, the counts
 * \f$ Y \f$ that satisfy them for every \f$ c' \f$ are those for which the
 * flow of the factor \f$ g \f$ exists, so that the rows separated until
 * none is violated give the continuous relaxation of the structure with
 * the groups as factors, as the column generation of Pommerening et al.
 * (ICAPS 2021) does over the cost functions of the projections; only
 * their left-hand sides follow the initial state.
 *
 * With the shrinking by bisimulation [see set_structure()], each graph of
 * kStatic and kGroups has a node per class of the coarsest bisimulation of
 * the assignments to its variables, the classes separating the nodes by
 * the cost of their arc into the sink: as bisimulation preserves the
 * distances to the sink for every cost function of the operators
 * (Helmert, Haslum, Hoffmann and Nissim, JACM 2014), the continuous
 * relaxation, which is the optimal cost partitioning over the factors,
 * keeps its value in every state, with fewer nodes and arcs
 * [see get_state_nodes()].
 *
 * An effect that sets the value it requires changes nothing, and it is
 * dealt with as a prevail condition. An operator that has been disabled
 * [see get_available() and close_ops()] has its Variable fixed to 0 and its
 * arcs closed.
 *
 * With design costs \f$ f_o \f$ [see set_design_costs()], the operators
 * have to be built before they are used, as the arcs of a network design
 * problem: the AbstractBlock of the operators has the binary
 * \f$ z_o \f$ with costs \f$ f_o \f$ and the rows \f$ Y_o \leq U_o z_o \f$
 * (with no time index) or \f$ x_{o,t} \leq z_o \f$ (over a horizon). The
 * rows being in that AbstractBlock, the father keeps the shape that
 * LagrangianDualSolver requires, and the \f$ z_o \f$ can be the
 * here-and-now Variable of a TwoStageStochasticBlock whose scenarios change
 * the other data of the task.
 *
 * The netCDF format of a PlanningBlock has the dimensions NumVars, NumGoals,
 * NumOperators, NumPrevails and NumEffects, and the variables Domain and
 * Init (over NumVars), GoalVar and GoalVal (over NumGoals), Cost and
 * Available (over NumOperators), PrevailStart and EffectStart (over
 * NumOperators, the position of the first prevail condition and of the
 * first effect of each operator), PrevailVar and PrevailVal (over
 * NumPrevails), EffectVar, EffectPre and EffectPost (over NumEffects),
 * and, if there are design costs, DesignCost (over NumOperators), and if
 * there are budgets, Budget (over NumOperators, +infinity for none). If
 * some effect is conditional, the optional dimension NumEffectConds holds
 * the variables EffectCondVar and EffectCondVal (the conditions, over
 * NumEffectConds), with EffectCondStart (over NumEffects, the position of
 * the first condition of each effect, 0 for the first one, nondecreasing
 * and at most NumEffectConds); a file without them has no
 * conditional effect. If some variable is derived, the optional variable
 * Layer (over NumVars) holds the axiom layers, -1 for the primary
 * variables, and the rules, if any, are the optional dimensions NumAxioms
 * and NumAxiomConds with the variables AxiomVar and AxiomValue (the head
 * of each rule, over NumAxioms), AxiomCondStart (over NumAxioms, the
 * position of the first fact of the body of each rule, as
 * EffectCondStart), AxiomCondVar and AxiomCondVal (the bodies, over
 * NumAxiomConds, absent if all of them are empty); a file without Layer
 * has no derived variable. The
 * structure, if any, is the pair of attributes Structure and StructureValue
 * (the horizon, or the bound on the optimal cost) [see set_structure()],
 * and a PlanningBlock read back builds it, unless its BlockConfig chooses
 * another one.
 * The groups of kGroups, if they have been given [see
 * set_variable_groups()], are the optional dimensions NumGroups and
 * NumGroupVars with the variables GroupStart (over NumGroups, the position
 * of the first variable of each group) and GroupVar (over NumGroupVars),
 * and the center of kStar, if it has been given [see set_star_center()],
 * the optional dimension NumCenter with the variable Center; a copy read
 * back from netCDF, as that of each scenario of a TwoStageStochasticBlock,
 * then builds the same structures. */

class PlanningBlock : public Block
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// a prevail condition, the variable and its value
 using Prevail = std::pair< Index , Index >;

 /// an effect: the variable, the value required (-1 for any), the new one
 /// and the conditions under which it fires, none if it is unconditional;
 /// the effects of an operator are kept in the order of the file, which
 /// decides the last one that fires on a variable
 struct Effect {
  Index f_var;  ///< the variable changed
  int f_pre;    ///< the value it must have before, -1 for any
  Index f_post; ///< the value it has after
  std::vector< Prevail > f_cond = {};  ///< the conditions, empty if none
  };

 /// an operator of the task
 struct Operator {
  std::string f_name;               ///< the name, for printing a plan
  std::vector< Prevail > f_prevail; ///< the prevail conditions
  std::vector< Effect > f_effect;   ///< the effects
  double f_cost = 1;                ///< the cost, nonnegative
  };

 /// an axiom (a rule): it sets the derived variable f_var to f_value when
 /// its body f_body holds in the extended state [see the class comments]
 struct Axiom {
  Index f_var;                    ///< the derived variable of the head
  Index f_value;                  ///< the value it gives
  std::vector< Prevail > f_body;  ///< the body, empty if always true
  };

 /// a transport row: the fact u = b, the variable v and the set S of its
 /// values [see separate_transport_rows()]
 struct TransportCut {
  Index f_u;                 ///< the variable of the fact
  Index f_b;                 ///< the value of the fact
  Index f_v;                 ///< the variable that carries it
  std::vector< Index > f_S;  ///< the values of f_v in S, increasing

  auto operator<=>( const TransportCut & ) const = default;
  bool operator==( const TransportCut & ) const = default;
  };

 /// what get_dual_distances() throws when a reduced cost of the dual
 /// solution is negative beyond its tolerance on an arc of infinite capacity
 class NegativeReducedCost : public std::logic_error {
  public:
  using std::logic_error::logic_error;
  };

 /// the structures the PlanningBlock can be given [see set_structure()]
 enum structure_type {
  kNoStructure = 0 ,  ///< no sub-Block
  kStatic = 2 ,       ///< flows with no time index and the counts
  kTimeExpanded = 3 , ///< flows over a horizon and the operators per step
  kGroups = 4 ,       ///< as kStatic, with flows over groups of variables
  kChoose = 5 ,       ///< kStatic or kGroups, chosen by a rule
  kStar = 6           ///< as kTimeExpanded, a master and the leaves
  };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor of PlanningBlock, taking a pointer to the father Block
 /** Constructor of PlanningBlock. It accepts a pointer to the father Block
  * (defaulting to nullptr, both because the root Block has no father and so
  * that this can also be used as the void constructor required by the Block
  * factory). The PlanningBlock is empty: no variable and no operator. */

 explicit PlanningBlock( Block * father = nullptr )
  : Block( father ) , f_structure( kNoStructure ) , f_horizon( 0 ) ,
    f_bound( 0 ) , f_YB( nullptr ) , AR( 0 ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of PlanningBlock: deletes the sub-Block

 ~PlanningBlock() override { guts_of_destructor(); }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

 /// loads the task from memory, moving the data
 /** Loads the task out of the domain sizes \p Domain, the initial state
  * \p Init (one value per variable), the goal \p Goal (pairs of a variable
  * and its value) and the operators \p Ops, all of which are moved; every
  * operator is available. The structure, if any, is thrown away, and
  * set_structure() can be called again. Throws std::invalid_argument if the
  * data are not consistent; if there is any Solver attached, a
  * NBModification is issued. */

 void load( std::vector< Index > && Domain , std::vector< Index > && Init ,
	    std::vector< Prevail > && Goal , std::vector< Operator > && Ops ) {
  load( std::move( Domain ) , std::move( Init ) , std::move( Goal ) ,
	std::move( Ops ) , {} , {} );
  }

/*--------------------------------------------------------------------------*/
 /// loads the task from memory, with derived variables and axioms
 /** As the load() above, with the axiom layers \p Layer, one per variable
  * (-1 for a primary one, the layer \f$ \geq 0 \f$ for a derived one),
  * and the axioms \p Axioms, both moved [see the class comments]; the
  * value of a derived variable in \p Init is its default. An empty \p Layer
  * means that every variable is primary, and then \p Axioms must be empty
  * too. */

 void load( std::vector< Index > && Domain , std::vector< Index > && Init ,
	    std::vector< Prevail > && Goal , std::vector< Operator > && Ops ,
	    std::vector< int > && Layer , std::vector< Axiom > && Axioms );

/*--------------------------------------------------------------------------*/
 /// loads the PlanningBlock out of an istream in the format of output.sas
 /** Loads the task out of \p input, in the format of the file output.sas
  * that the translator of Fast Downward writes (version 3); \p frmt is
  * ignored. With the metric 0 every operator costs 1. The effects may be
  * conditional, and the variables derived with their axiom layers and the
  * rules of the "begin_rule" blocks (the number of facts of the body, the
  * facts, and the variable of the head with its default, which has to be
  * its initial value, and the value it gives) [see the class comments];
  * any syntax error throws std::invalid_argument. */

 void load( std::istream & input , char frmt = 0 ) override;

 using Block::load;  ///< the load() from a file name

/*--------------------------------------------------------------------------*/
 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the format of
  * PlanningBlock [see the class comments]. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 /// sets the structure of the PlanningBlock
 /** Sets the structure of the PlanningBlock, given by \p strc if it is not
  * nullptr, else by the f_structure_Configuration of the BlockConfig; if
  * neither is there, the structure is left as it is. The Configuration is
  * either a SimpleConfiguration< int >, the structure_type, or a
  * SimpleConfiguration< std::pair< int , double > >, the structure_type and
  * a number: the bound \f$ \bar{C} \f$ on the cost of an optimal plan for
  * kStatic and kGroups (if it is not positive, the number of states bounds
  * the counts) and the horizon \f$ T \f$, which is mandatory, for
  * kTimeExpanded and kStar [see the class comments].
  *
  * If the f_extra_Configuration of the BlockConfig is a
  * SimpleConfiguration< std::pair< int , int > >, it gives the options of
  * the groups as well: the k of set_systematic_groups() and, if the second
  * number is not 0, set_label_combination(). It can also be a
  * SimpleConfiguration< std::map< std::string , Configuration * > >, each
  * key an option, any missing one keeping its value:
  *
  * - "groups", a SimpleConfiguration< std::pair< int , int > >, the options
  *   of the groups as above;
  * - "landmarks", a SimpleConfiguration< int >, set_landmark_rows() if not 0;
  * - "visits", a SimpleConfiguration< int >, set_visit_rows() if not 0;
  * - "cover", a SimpleConfiguration< int >, set_group_cover() if not 0;
  * - "h2", a SimpleConfiguration< int >, the pruning of the task by the h^2
  *   mutexes [see prune_task()] if not 0, with "h2_time" and "h2_memory",
  *   two SimpleConfiguration< double >, its time in seconds and its memory
  *   in MiB (10 and 256 by default);
  * - "h2_disambiguation", a SimpleConfiguration< int >, if not 0 the
  *   graphs of kStatic and kGroups disambiguated by the h^2 mutexes [see
  *   the class comments], which implies the pruning of "h2"; with a goal
  *   penalty nothing is disambiguated;
  * - "bisimulation", a SimpleConfiguration< int >, if not 0 the graphs of
  *   kStatic and kGroups shrunk to their coarsest bisimulation [see the
  *   class comments];
  * - "pairs", a SimpleConfiguration< int >, if not 0 the list of the pair
  *   rows of kStatic and kGroups [see generate_dynamic_constraints()], and
  *   "pairs_eps", a SimpleConfiguration< double >, the violation above
  *   which a row is added (1e-6 by default);
  * - "choice_solver", a BlockSolverConfig, and "choice_ratio",
  *   "choice_arcs" and "choice_time", three SimpleConfiguration< double >,
  *   the rule of kChoose (by default 1.2, 2e5 and 0.5).
  *
  * The rule of kChoose takes kGroups if (i) its graphs have at most
  * choice_arcs arcs (counted before they are built, the labels not
  * combined), and, if there is a choice_solver, (ii) the value
  * \f$ h_G \f$ of the continuous relaxation of kGroups at \f$ s_0 \f$ and
  * that \f$ h_S \f$ of kStatic satisfy \f$ h_G > h_S \f$ and
  * \f$ h_G \geq \f$ choice_ratio \f$ h_S \f$, and (iii) the Solver of
  * the choice_solver has found \f$ h_G \f$ in at most choice_time seconds
  * (no limit if it is not positive); kStatic otherwise. The two values are
  * the lower bounds of the first Solver that the choice_solver registers to
  * a copy of the PlanningBlock with that structure, the Variable being
  * those of the f_static_variables_Configuration of the BlockConfig (say,
  * continuous) and no landmark row; the time is measured, and hence (iii)
  * depends on the machine and its load.
  *
  * The disambiguation and the shrinking hold for the goal of the build:
  * once the structure is built with either, chg_goal() throws
  * std::logic_error. None of the options is saved in netCDF.
  *
  * The structure can be changed as long as the abstract representation has
  * not been generated, the sub-Block being thrown away and built anew;
  * after that it throws std::logic_error. */

 void set_structure( Configuration * strc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// sets the groups of variables of kGroups
 /** Sets the groups of variables over which kGroups builds its flows, each
  * a nonempty set of variables (the groups may overlap); an empty vector
  * gives the default ones [see the class comments]. A group must have at
  * most 1e6 assignments. If the structure is kGroups it is built again,
  * which throws std::logic_error once the abstract representation has been
  * generated; the groups are saved in netCDF [see the class comments], and
  * forgotten when a new task is loaded otherwise. */

 void set_variable_groups( std::vector< std::vector< Index > > && groups );

/*--------------------------------------------------------------------------*/
 /// asks for the systematic groups of at most k variables
 /** With \p k > 0, the default groups of kGroups [see set_variable_groups()]
  * are the interesting patterns of at most \p k variables of Pommerening,
  * R\"oger and Helmert (IJCAI 2013), as the systematic generator of Fast
  * Downward builds them [see systematic_groups()]; with 0, the default,
  * they are the pairs of the class comments. The choice is saved in
  * netCDF, and the structure is built again as in set_variable_groups(). */

 void set_systematic_groups( Index k );

 /// the k of set_systematic_groups(), 0 if none
 [[nodiscard]] Index get_systematic_groups( void ) const { return( f_sys ); }

 /// the interesting patterns of at most k variables
 /** Returns the interesting patterns of at most \p k variables, in the
  * systematic order of Pommerening, Röger and Helmert: first the patterns
  * whose variables are all ancestors of a goal variable in the pattern (the
  * SGA patterns), grown from each goal variable by the variables that are
  * preconditions of the operators that change the pattern, and then the
  * unions of two disjoint ones, the second containing a variable that the
  * first reaches by a precondition-to-effect or effect-to-effect arc of the
  * causal graph and that is not a precondition of its operators. The
  * conditions of an effect are preconditions of it, as in the causal graph
  * of Pommerening, Röger and Helmert. */

 [[nodiscard]] std::vector< std::vector< Index > > systematic_groups( Index k )
  const;

/*--------------------------------------------------------------------------*/
 /// asks for the combination of the labels
 /** With \p lc, in the graph of each factor of kStatic and kGroups the
  * operators that induce the same transitions, with the same kind of
  * linking row, are one label (Pommerening et al., ICAPS 2021): one set of
  * arcs, with capacity the sum of their bounds, and one linking row
  * \f$ \sum_{ a \in A_P( \ell ) } f^P_a = \sum_{ o \in \ell } Y_o \f$,
  * instead of one set of parallel arcs and one row per operator. The
  * continuous relaxation, and hence the Lagrangian dual, keep their value,
  * with fewer arcs, rows and multipliers [see get_labels()]. The choice is
  * saved in netCDF, and the structure is built again as in
  * set_design_costs(). */

 void set_label_combination( bool lc = true );

/*--------------------------------------------------------------------------*/
 /// asks for the landmark rows of kStatic and kGroups
 /** With \p lm, kStatic and kGroups have the landmark rows
  * \f$ \sum_{ o \in L } Y_o \geq 1 \f$ of the disjunctive action
  * landmarks \f$ L \f$ of the LM-cut heuristic at the initial state, in a
  * list of dynamic rows of the AbstractBlock of the operators [see the
  * class comments and get_landmark_rows()]; the other structures have none.
  * The rows are generated with the abstract constraints, and after that
  * they follow the changes of the initial state, of the goal, of the costs
  * and of the availability of the operators: the row of a set that is no
  * longer a landmark gets left-hand side 0, redundant since the operator
  * counts are non-negative, that of a set that is a landmark again gets
  * back 1, and a landmark never met before adds a row, so that the matrix
  * changes only when a new landmark is met (the Modification of the rows
  * are issued with the \p issueAMod of the method that changes the data).
  * The choice is not saved in netCDF; it
  * can be changed as long as the abstract representation has not been
  * generated, after that it throws std::logic_error. */

 void set_landmark_rows( bool lm = true );

 /// whether there are landmark rows [see set_landmark_rows()]
 [[nodiscard]] bool has_landmark_rows( void ) const { return( f_lmrows ); }

 /// the list of the landmark rows, empty if there are none
 [[nodiscard]] const std::list< FRowConstraint > & get_landmark_rows( void )
  const { return( v_lmrow ); }

 /// the landmarks of the rows, the operators of each ordered by index, in
 /// the order of get_landmark_rows(): those met so far, landmarks now or
 /// not [see is_landmark_on()]
 [[nodiscard]] const std::vector< std::vector< Index > > & get_landmarks(
						    void ) const {
  return( v_lmset );
  }

 /// whether the i-th set of get_landmarks() is a landmark of the current
 /// data, i.e., its row has left-hand side 1 (0 otherwise)
 [[nodiscard]] bool is_landmark_on( Index i ) const {
  return( v_lmon.at( i ) != 0 );
  }

 /// the LM-cut heuristic of the task, built at the first call [see
 /// PlanningLMCut], valid until a new task is loaded or pruned
 PlanningLMCut & get_lmcut( void );

/*--------------------------------------------------------------------------*/
 /// asks for the visit rows of kStatic and kGroups
 /** With \p vr, kStatic and kGroups have the visit rows of the class
  * comments: the binary Variable \f$ y_{v,d} \f$ and \f$ \bar{y}_{v,d}
  * \f$, after the \f$ Y_o \f$ in the AbstractBlock of the operators [see
  * get_visit_variables()], and the rows, in a static list of rows of the
  * same AbstractBlock [see get_visit_rows()]; the other structures have
  * none. The rows are written in the \f$ Y_o \f$ alone, so that the
  * Lagrangian dual of the linking rows keeps the same sub-Block. The
  * Variable are built with the structure and the rows with the abstract
  * constraints; after that, only the right-hand sides follow the initial
  * state [see chg_init()], and the coefficient \f$ - U_o \f$ of the rows
  * \f$ Y_o \leq U_o \, y_{v,d} \f$ follows the costs and the budgets
  * (the row being inactive, with right-hand side \f$ +\infty \f$ and
  * coefficient 0, while \f$ U_o = +\infty \f$). With a continuous
  * relaxation of value 1 [see generate_abstract_variables()] the
  * \f$ y \f$ are in \f$ [ 0 , 1 ] \f$. The choice is not saved in
  * netCDF; it can be changed as long as the abstract representation has
  * not been generated, after that it throws std::logic_error. */

 void set_visit_rows( bool vr = true );

 /// whether there are visit rows [see set_visit_rows()]
 [[nodiscard]] bool has_visit_rows( void ) const { return( f_visits ); }

 /// the visit rows, empty if there are none or they have not been
 /// generated
 [[nodiscard]] const std::vector< FRowConstraint > & get_visit_rows( void )
  const {
  static const std::vector< FRowConstraint > none;
  return( v_vrow ? *v_vrow : none );
  }

 /// the fact \f$ ( v , d ) \f$ on which the right-hand side of the k-th
 /// visit row depends, \f$ [ s( v ) = d ] \f$ or \f$ 1 - [ s( v ) = d ]
 /// \f$, or ( Inf< Index >() , Inf< Index >() ) if it does not depend on
 /// the initial state
 [[nodiscard]] std::pair< Index , Index > get_visit_row_fact( Index k )
  const {
  const auto & r = v_vdesc.at( k );
  if( ( r.f_kind == VisitRow::kVisit ) || ( r.f_kind == VisitRow::kReEntry ) ||
      ( r.f_kind == VisitRow::kNoRevisit ) )
   return( std::make_pair( r.f_var , r.f_value ) );
  return( std::make_pair( Inf< Index >() , Inf< Index >() ) );
  }

 /// a Variable of the visit rows: the fact \f$ ( v , d ) \f$ and whether
 /// it is \f$ \bar{y}_{v,d} \f$ rather than \f$ y_{v,d} \f$
 struct VisitVariable {
  Index f_var;    ///< the variable v
  Index f_value;  ///< the value d
  bool f_re;      ///< true for \f$ \bar{y}_{v,d} \f$
  };

 /// the Variable of the visit rows, in the order of get_visit_y()
 [[nodiscard]] const std::vector< VisitVariable > & get_visit_variables(
							    void ) const {
  return( v_vvar );
  }

 /// the k-th Variable of the visit rows [see get_visit_variables()];
 /// throws std::logic_error if there is none
 [[nodiscard]] ColVariable & get_visit_y( Index k ) const {
  if( ( ! v_yvis ) || ( k >= v_yvis->size() ) )
   throw( std::logic_error( "PlanningBlock::get_visit_y: no such "
			    "Variable" ) );
  return( ( *v_yvis )[ k ] );
  }

/*--------------------------------------------------------------------------*/
 /// asks for the cover of the systematic groups
 /** With \p gc, the default groups of kGroups [see set_variable_groups()]
  * that are the systematic groups of set_systematic_groups() are completed
  * by a group of one variable for each variable in none of them, so that
  * every variable is in a factor: the continuous relaxation does not
  * decrease, since the factors only grow. Groups given to
  * set_variable_groups() are kept as they are. The choice is not saved in
  * netCDF, and the structure is built again as in set_variable_groups(). */

 void set_group_cover( bool gc = true );

 /// whether the systematic groups are covered [see set_group_cover()]
 [[nodiscard]] bool has_group_cover( void ) const { return( f_cover ); }

 /// appends to cuts the transport rows violated by the operator counts Y
 /** For a fact \f$ u = b \f$ and a variable \f$ v \neq u \f$ whose value
  * every producer of \f$ u = b \f$ (an operator with an effect
  * \f$ ( u , p , b ) \f$, \f$ p \neq b \f$) fixes, let \f$ s_a( Y ) \f$
  * be the sum of the \f$ Y_o \f$ of the producers that leave \f$ v = a \f$
  * and \f$ t_a( Y ) \f$ that of the operators with an effect
  * \f$ ( u , b , \cdot ) \f$ that require \f$ v = a \f$ (by a prevail
  * condition or an effect). Every maximal interval of a plan in which
  * \f$ u = b \f$ holds starts with a producer, or in the initial state
  * \f$ s \f$, and ends with at most one such operator, and \f$ v \f$ goes
  * from its value at the start to its value at the end; hence, for every
  * \f$ S \subseteq D_v \f$,
  * \f[
  *  \sum_{ a \in S } t_a( Y ) - \sum_{ a \in S } s_a( Y ) - e_S( Y )
  *  \leq [ s( u ) = b ] [ s( v ) \in S ]
  * \f]
  * where \f$ e_S( Y ) \f$, the entries of \f$ v \f$ into \f$ S \f$, is the
  * sum of the \f$ Y_o \f$ of the effects \f$ ( v , p , q ) \f$ with
  * \f$ p \notin S \f$ and \f$ q \in S \f$, \f$ p = -1 \f$ included. The
  * row holds for every plan from \f$ s \f$, and only its right-hand side
  * depends on \f$ s \f$. For each such pair of \f$ u = b \f$ and
  * \f$ v \f$ the most violated row is found by a minimum cut in the domain
  * transition graph of \f$ v \f$; it is appended if it is violated by more
  * than \p eps and is not a row already [see add_transport_rows()]. With
  * conditional effects, a producer is an effect \f$ ( u , p , b ) \f$ with
  * any conditions, and \f$ v \f$ is fixed by \f$ o \f$ if \f$ o \f$ sets
  * it unconditionally and no conditional effect of \f$ o \f$ is on it, or
  * else if \f$ o \f$ does not change it and \f$ pre( o ) \f$ or the
  * conditions of the effect give its value; the pair of \f$ u = b \f$ and
  * \f$ v \f$ is left out if some producer does not fix \f$ v \f$. The
  * consumers in \f$ t_a \f$ are only the operators all whose effects on
  * \f$ u \f$ are unconditional, and \f$ e_S \f$ counts the conditional
  * effects too, so that the row holds for every plan. A derived variable
  * carries no fact, its prevail conditions being left out.
  * \p Y has one count per operator, and \f$ s \f$ is the current initial
  * state. */
 void separate_transport_rows( const std::vector< double > & Y ,
			       std::vector< TransportCut > & cuts ,
			       double eps = 1e-6 );

 /// adds the transport rows of cuts that are not rows already
 /** Adds to the AbstractBlock of the operator counts of kStatic and
  * kGroups the rows of \p cuts [see separate_transport_rows()] that are not
  * rows already, with the right-hand side of the current initial state;
  * the rows follow the initial state [see chg_init()]. The other
  * structures have none, and nothing is done. */
 void add_transport_rows( const std::vector< TransportCut > & cuts ,
			  ModParam issueAMod = eNoBlck );

 /// the list of the transport rows, empty if there are none
 [[nodiscard]] const std::list< FRowConstraint > & get_transport_rows(
						    void ) const {
  return( v_trow );
  }

 /// the cuts of the transport rows, in the order of get_transport_rows()
 [[nodiscard]] const std::vector< TransportCut > & get_transport_cuts(
						    void ) const {
  return( v_tcut );
  }

/*--------------------------------------------------------------------------*/
 /// separates the pair rows violated by the current operator counts
 /** With the option "pairs" [see set_structure()], separates the pair rows
  * [see the class comments] violated by the current values \f$ Y^* \f$ of
  * the Variable of the operators of kStatic and kGroups (those that a
  * Solver has written, e.g., the :MILPSolver of a continuous relaxation
  * with intRelaxIntVars 2, which calls this after each solve), and adds
  * them to the dynamic list "Pair" of the AbstractBlock of the operators,
  * issuing the Modification of Block::add_dynamic_constraints(); the
  * sub-Block separate theirs first, as in Block. For each candidate group
  * \f$ g \f$, i.e., each default group of kGroups [see
  * set_variable_groups()] of at least two variables that is not a factor,
  * the most violated row is found by the linear program
  * \f[
  *  \max \Bigl\{ \phi_{ n_g( s ) } - \sum_o c'_o Y^*_o \;:\;
  *  \phi_n - \phi_m \leq c'_o \;\; \forall\, ( n , m ) \in A_g( o ) ,\;
  *  \phi_n \leq 0 \;\; \forall\, ( n , \tau_g ) \text{ open} ,\;
  *  -1 \leq c'_o \leq 1 \Bigr\}
  * \f]
  * (\f$ c'_o \geq 0 \f$ if \f$ o \f$ may leave the node of \f$ g \f$ as it
  * is, and \f$ | \phi_n | \leq | N_g | + 1 \f$), whose \f$ \phi \f$ are
  * potentials of the graph of \f$ g \f$ under \f$ c' \f$; it is an
  * AbstractBlock solved by the first Solver that the BlockSolverConfig
  * \p dycc registers to it (if \p dycc is nullptr, that of the
  * f_dynamic_constraints_Configuration of the BlockConfig; if neither is a
  * BlockSolverConfig, std::logic_error is thrown). The distances
  * \f$ d_g^{c'} \f$ of all the nodes are then computed exactly, by the
  * Bellman-Ford algorithm from the sink (\f$ \phi \f$ proves that there is
  * no cycle of negative cost), and the row is added if
  * \f$ d_g^{c'}( n_g( s ) ) - c'^\top Y^* \f$ is above "pairs_eps".
  * The rows hold for every initial state, every availability of the
  * operators (the graph has the arcs of all of them) and every cost;
  * chg_init() moves their left-hand sides, and chg_goal() computes the
  * distances again. A node that cannot reach the sink gives the left-hand
  * side \f$ +\infty \f$, i.e., the initial state is a dead end. With no
  * option, no structure, a structure over a horizon or no abstract
  * constraint it does nothing but the sub-Block; with a goal penalty it
  * throws std::logic_error. */

 void generate_dynamic_constraints( Configuration * dycc = nullptr )
  override;

 /// whether the pair rows are separated [see generate_dynamic_constraints()]
 [[nodiscard]] bool has_pair_rows( void ) const { return( f_pairs ); }

 /// the list of the pair rows, empty if there are none
 [[nodiscard]] const std::list< FRowConstraint > & get_pair_rows( void )
  const { return( v_prow ); }

 /// the group of variables of each pair row, in the order of get_pair_rows()
 [[nodiscard]] std::vector< std::vector< Index > > get_pair_groups( void )
  const;

 /// whether the graphs are disambiguated by the h^2 mutexes [see
 /// set_structure()]
 [[nodiscard]] bool has_h2_disambiguation( void ) const { return( f_h2dis ); }

 /// whether the graphs are shrunk by bisimulation [see set_structure()]
 [[nodiscard]] bool has_bisimulation( void ) const { return( f_bisim ); }

/*--------------------------------------------------------------------------*/
 /// prunes the task by the h^2 mutexes
 /** Computes the h^2 mutexes of the task, forward from the initial state and
  * backward from the goal [see PlanningH2], within \p max_time seconds and
  * \p max_mbytes MiB, and removes from the task the dead operators, those
  * that no plan from the initial state can use; the other operators keep
  * their order, the variables and their values stay as they are, and
  * get_original_op() gives the index each operator had when the task was
  * loaded. The optimal cost from the initial state, and from every state
  * reachable from it, is the same, but not that from other states, nor
  * that with another goal: the pruning is for a task whose initial state
  * moves along its plans, as in a search. Returns the h2_status of
  * PlanningH2::compute(), and if the task has no plan every operator is
  * removed. If any operator is removed and there is any Solver attached,
  * an NBModification is issued; the structure, if built, is built again,
  * which throws std::logic_error once the abstract representation has been
  * generated. Design costs and budgets, if any, are removed with their
  * operators. With
  * the disambiguation [see set_structure()] the mutexes are kept, and the
  * graphs of the structure are built with them. On a task with conditional
  * effects or axioms nothing is computed and nothing is pruned, the return
  * value
  * being PlanningH2::kSkipped [see PlanningH2::compute()], and the graphs
  * are not disambiguated. */

 int prune_task( double max_time = 10 , double max_mbytes = 256 );

 /// the index that operator o had when the task was loaded
 [[nodiscard]] Index get_original_op( Index o ) const {
  return( v_orig.empty() ? o : v_orig.at( o ) );
  }

 /// the number of mutexes of two variables found by the last prune_task()
 [[nodiscard]] Index get_h2_mutexes( void ) const { return( f_h2mutex ); }

 /// the number of facts in no relevant state found by the last prune_task()
 [[nodiscard]] Index get_h2_unreachable( void ) const { return( f_h2unr ); }

 /// the operators removed by prune_task(), by their original indices
 [[nodiscard]] const std::vector< Index > & get_pruned_ops( void ) const {
  return( v_pruned );
  }

 /// whether the labels are combined [see set_label_combination()]
 [[nodiscard]] bool has_label_combination( void ) const
  { return( f_lcomb ); }

 /// the labels of the graph of factor i of kStatic and kGroups, each the
 /// operators that share its arcs (one each without set_label_combination())
 [[nodiscard]] const std::vector< std::vector< Index > > & get_labels(
							  Index i ) const {
  return( v_lab.at( i ) );
  }

/*--------------------------------------------------------------------------*/
 /// sets the design costs of the operators
 /** Sets the design costs \f$ f_o \geq 0 \f$ of the operators, one per
  * operator, or none with an empty vector. With design costs, the
  * structures but kStar have the design Variable \f$ z_o \in \{ 0 , 1 \}
  * of each operator in the AbstractBlock of the operators, with cost
  * \f$ f_o \f$ in its Objective, and the rows \f$ Y_o \leq U_o z_o \f$
  * with no time index (\f$ U_o \f$ being there the number of states if it
  * is \f$ +\infty \f$, which must then fit a double) or
  * \f$ x_{o,t} \leq z_o \f$ over a horizon, in the same AbstractBlock:
  * an operator can be used only if it is built, i.e., the task is that of
  * a network design problem [see the class comments]; kStar throws. The
  * design costs are data of the task, saved in netCDF and forgotten when a
  * new task is loaded; if the structure has been built it is built again,
  * which throws std::logic_error once the abstract representation has been
  * generated [see chg_design_costs() for changing the costs later]. */

 void set_design_costs( std::vector< double > && costs );

/*--------------------------------------------------------------------------*/
 /// sets the budgets of the operators
 /** Sets the budget \f$ b_o \f$ of each operator, the number of times a
  * plan may apply it [see the class comments], one per operator, each a
  * nonnegative integer or \f$ +\infty \f$; an empty vector gives none,
  * i.e., all \f$ +\infty \f$, which is the default. The bounds
  * \f$ U_o \f$ of kStatic and kGroups become
  * \f$ \min\{ U_o , b_o \} \f$; a structure over a horizon throws
  * std::invalid_argument if a budget is finite. The budgets are data of the
  * task, checked by is_plan(), saved in netCDF and forgotten when a new
  * task is loaded; if the structure has been built it is built again,
  * which throws std::logic_error once the abstract representation has been
  * generated [see chg_operator_budgets() for changing them later]. */

 void set_operator_budgets( std::vector< double > && budgets );

 /// the budgets of the operators, empty if there are none [see
 /// set_operator_budgets()]
 [[nodiscard]] const std::vector< double > & get_operator_budgets( void )
  const { return( v_Budget ); }

 /// the budget of operator o, \f$ +\infty \f$ if there is none
 [[nodiscard]] double get_operator_budget( Index o ) const {
  return( v_Budget.empty() ? Inf< double >() : v_Budget.at( o ) );
  }

/*--------------------------------------------------------------------------*/
 /// asks for a future cost on the final state, as a stage of SDDP
 /** With \p fc, kTimeExpanded has one more sub-Block, last, a
  * PolyhedralFunctionBlock whose PolyhedralFunction, empty and bounded
  * below by 0, has as active Variable the final state, i.e., the flow on
  * the arc into the sink from the value d of variable v at the last step,
  * for each v and d in this order [see get_end_state_var()], which is the
  * one-hot encoding of the final state of a plan. The PlanningBlock is then
  * the problem of a stage of an SDDPBlock, the BendersBFunction of the stage
  * writing the initial state, with the same encoding, into the flow
  * conservation rows of the nodes of step 0 [see get_state_row()], and the
  * future cost being in the PolyhedralFunction; the goal, if any, is that
  * of the last stage. The choice is saved in netCDF; the other structures
  * throw, and the structure is built again as in set_design_costs(). */

 void set_future_cost( bool fc = true );

/*--------------------------------------------------------------------------*/
 /// asks for the copy of the state, as a stage of SDDiP
 /** With \p sc, a PlanningBlock with the future cost [see
  * set_future_cost()] has the form of a stage of SDDiP (Zou, Ahmed and
  * Sun, Math. Program. 2019): its only sub-Block is a PlanningBlock of the
  * same task and structure, with the future cost, whose initial state is
  * no longer the data but the flow on an arc from a source to the node of
  * each value of each variable at step 0 [see get_source_var()], and this
  * PlanningBlock holds the rows that copy the state into these flows,
  * \f$ z_{v,d} = 0 \f$, one per value of each variable but the last, in
  * the order of get_end_state_var(), whose sides the
  * BendersBFunction of the stage writes [see get_state_row()]; that of the
  * last value is implied, the flows out of the source and the components
  * of the state of a variable summing to 1, and with it the multipliers of
  * the rows of a variable could all be shifted by the same constant without
  * changing the Lagrangian dual, which a bundle method would follow.
  * Relaxing these rows only, a LagrangianDualSolver on this PlanningBlock
  * gives the Lagrangian cuts of SDDiP, with the stage solved as it is (say,
  * as an integer program) by the Solver of the sub-Block; since the state
  * is binary, the Lagrangian dual is the value of the stage at each state.
  * The data and its changes go to the sub-Block as well, the choice is
  * saved in netCDF, and the structure is built again as in
  * set_design_costs(). */

 void set_state_copy( bool sc = true );

/*--------------------------------------------------------------------------*/
 /// makes the goal soft, a penalty per variable that misses it
 /** With \p p > 0, the arc into the sink from a value other than that of
  * the goal costs \p p instead of being closed, i.e., each variable with a
  * goal that ends at another value costs \p p, and with \p p larger than
  * the cost of any plan the optimal plans are those of the task whenever
  * there are any; with 0, the default, the goal is a constraint. A soft
  * goal gives the stages of SDDP their complete recourse: from any state
  * the last stage has a solution, and the Lagrangian dual of the copy of
  * the state [see set_state_copy()] is finite. With no bound on the cost of
  * an optimal plan given to set_structure(), the penalty gives one, which
  * makes finite the bounds U_o of kStatic and kGroups of the operators of
  * positive cost, and so the big-M of their design rows [see the class
  * comments]. The penalty is saved in
  * netCDF, and the structure is built again as in set_design_costs(). */

 void set_goal_penalty( double p );

 /// the penalty of the goal [see set_goal_penalty()], 0 if it is hard
 [[nodiscard]] double get_goal_penalty( void ) const { return( f_gpen ); }

/*--------------------------------------------------------------------------*/
 /// sets the center of kStar
 /** Sets the variables of the center of kStar, the others being the leaves;
  * an empty vector gives the default one [see the class comments]. If the
  * structure is kStar it is built again, as in set_variable_groups(). */

 void set_star_center( std::vector< Index > && center );

/*--------------------------------------------------------------------------*/
 /// generates the Variable of the sub-Block, building them if needed
 /** The PlanningBlock has no Variable of its own: this builds the sub-Block
  * of the structure, if they are not there, and generates their Variable;
  * with no structure there is nothing to do. With \p stvv (or, if it is
  * nullptr, the f_static_variables_Configuration of the BlockConfig) a
  * SimpleConfiguration< int > of value 1, the Variable of the operators are
  * continuous, the \f$ Y_o \f$ nonnegative and the \f$ x_{o,t} \f$ in
  * \f$ [ 0 , 1 ] \f$, and so are the design Variable \f$ z_o \f$ and
  * the visit Variable \f$ y \f$ [see set_visit_rows()], in
  * \f$ [ 0 , 1 ] \f$, i.e., the problem is the continuous relaxation; of
  * value 2, the Variable of the operators alone are continuous and the
  * design and visit ones stay binary, as in a network design problem
  * whose flows are continuous (e.g., for the Benders decomposition of a
  * stochastic design whose scenarios are linear programs); otherwise they
  * are all integer or binary. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generates the linking Constraint, and these of the sub-Block
 /** Generates the rows that link the sub-Block [see the class comments],
  * the Constraint of the AbstractBlock and these of the MCFBlock. */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override;

/*--------------------------------------------------------------------------*/
 /// generates the Objective of the sub-Block
 /** The Objective of the PlanningBlock is empty, the costs of the operators
  * being in that of the AbstractBlock, but with kStar, where it holds the
  * costs of the operators of the master. */

 void generate_objective( Configuration * objc = nullptr ) override;

/*--------------------------------------------------------------------------*/
/*-------- Methods for reading the data of the PlanningBlock ---------------*/
/*--------------------------------------------------------------------------*/

 /// the sense of the Objective, which is to be minimized
 [[nodiscard]] int get_objective_sense( void ) const override final {
  return( Objective::eMin );
  }

 /// the number of state variables
 [[nodiscard]] Index get_NVars( void ) const { return( v_Domain.size() ); }

 /// the number of operators
 [[nodiscard]] Index get_NOps( void ) const { return( v_Ops.size() ); }

 /// the size of the domain of variable v
 [[nodiscard]] Index get_Domain( Index v ) const {
  return( v_Domain.at( v ) );
  }

 /// the initial state
 [[nodiscard]] const std::vector< Index > & get_Init( void ) const {
  return( v_Init );
  }

 /// the goal
 [[nodiscard]] const std::vector< Prevail > & get_Goal( void ) const {
  return( v_Goal );
  }

 /// the operator o
 [[nodiscard]] const Operator & get_Op( Index o ) const {
  return( v_Ops.at( o ) );
  }

 /// whether some effect of some operator is conditional
 [[nodiscard]] bool has_conditional_effects( void ) const {
  return( f_condeff );
  }

 /// whether some variable is derived [see the class comments]
 [[nodiscard]] bool has_axioms( void ) const { return( ! v_Layer.empty() ); }

 /// whether the variable v is derived
 [[nodiscard]] bool is_derived( Index v ) const {
  return( ( ! v_Layer.empty() ) && ( v_Layer.at( v ) >= 0 ) );
  }

 /// the axiom layer of the variable v, -1 if it is primary
 [[nodiscard]] int get_layer( Index v ) const {
  return( v_Layer.empty() ? -1 : v_Layer.at( v ) );
  }

 /// the axioms, in the order of the file
 [[nodiscard]] const std::vector< Axiom > & get_axioms( void ) const {
  return( v_Axioms );
  }

 /// whether some prevail condition, condition of an effect or fact of the
 /// goal asks a derived variable
 [[nodiscard]] bool asks_derived( void ) const;

 /// sets the derived entries of the state \p s to their values in its
 /// extended state [see the class comments], the primary ones being read
 /// and left as they are; nothing changes without derived variables
 void evaluate_axioms( std::vector< Index > & s ) const {
  if( ! v_Layer.empty() )
   eval_axioms( s );
  }

 /// whether the operator o is available, i.e., has not been disabled
 [[nodiscard]] bool get_available( Index o ) const {
  return( v_Avail.at( o ) );
  }

 /// the structure_type of the PlanningBlock
 [[nodiscard]] int get_structure_type( void ) const {
  return( f_structure );
  }

 /// the horizon of kTimeExpanded, 0 otherwise
 [[nodiscard]] Index get_horizon( void ) const { return( f_horizon ); }

 /// the number of MCFBlock of the current structure
 [[nodiscard]] Index get_number_flows( void ) const {
  return( v_flow.size() );
  }

 /// the i-th MCFBlock of the current structure: that of variable i, or of
 /// the i-th group with kGroups
 [[nodiscard]] MCFBlock * get_flow( Index i ) const {
  return( v_flow.at( i ) );
  }

 /// the variables of the i-th MCFBlock of the current structure
 [[nodiscard]] const std::vector< Index > & get_flow_variables( Index i )
  const { return( v_fvars.at( i ) ); }

 /// the number of nodes of the i-th MCFBlock of the current structure that
 /// are states (at step 0 over a horizon), i.e., the number of assignments
 /// to its variables, or of their classes if the graph is shrunk by
 /// bisimulation [see set_structure()]
 [[nodiscard]] Index get_state_nodes( Index i ) const {
  return( factor_nodes( i ) );
  }

 /// the node of the i-th MCFBlock of the current structure that is the
 /// state s (at step 0 over a horizon), one value per variable, those of
 /// the derived ones read as their defaults (the class
 /// of s if the graph is shrunk by bisimulation): that whose
 /// deficit chg_init() sets to -1 when s is the initial state, so that the
 /// value of the dual of the relaxation in another state changes by the
 /// potentials of these nodes alone [see MCFBlock::get_pi()]
 [[nodiscard]] Index get_state_node( Index i , const std::vector< Index > & s )
  const { return( node_of( i , s ) ); }

 /// the distances to the sink of factor i under the reduced costs
 /** For kStatic and kGroups, writes into \p d, of size get_state_nodes( i ),
  * the distance of each state node \f$ n \f$ of the i-th MCFBlock to its
  * sink \f$ \tau_i \f$ under the reduced costs of the dual solution written
  * in the PlanningBlock [see MCFBlock::get_pi() and
  * RowConstraint::get_dual()], i.e., for the arc \f$ a = ( p , q ) \f$ of
  * the label \f$ \ell \f$ [see get_labels()], of cost \f$ C_a \f$,
  * \f[
  *   d_a = C_a + \pi_i( p ) - \pi_i( q ) + \kappa_\ell \; ,
  * \f]
  * \f$ \kappa_\ell \f$ being the dual of the linking row of \f$ \ell \f$
  * in factor i (0 for the arcs into the sink). The length of an open arc of
  * positive capacity is \f$ \max\{ d_a , 0 \} \f$, the closed ones and those
  * of capacity 0 are left out, and the distances \f$ \bar{d}_i \f$ are
  * found by Dijkstra from the sink on the reversed graph, \f$ d( n ) =
  * \bar{d}_i( n ) \f$, \f$ +\infty \f$ if the sink is not reached from
  * \f$ n \f$.
  *
  * With the duals \f$ w_a = \min\{ d_a , 0 \} \f$ of the capacities, the
  * potentials \f$ \pi_i - \bar{d}_i \f$ are dual feasible as well, with
  * the same value at the sink: since \f$ \bar{d}_i( p ) \leq \max\{ d_a ,
  * 0 \} + \bar{d}_i( q ) \f$, the reduced cost \f$ d'_a = d_a -
  * \bar{d}_i( p ) + \bar{d}_i( q ) \f$ of every arc is at least
  * \f$ \min\{ d_a , 0 \} \f$, so that an arc of infinite capacity, on
  * which a dual solution of tolerance \f$ \delta \f$ has \f$ d_a \geq
  * -\delta \f$, keeps \f$ d'_a \geq -\delta \f$, and no tolerance is
  * taken off the distances. Hence the bound of the dual solution in a
  * state \f$ s \f$ [see the comments of PlanningSearchSolver] rises from
  * \f$ h_P( s ) \f$ to
  * \f[
  *   h_T( s ) = h_P( s ) + \sum_i \bar{d}_i( n_i( s ) ) \; ,
  * \f]
  * \f$ n_i( s ) \f$ being get_state_node( i , s ), with \f$ h_P( s ) \leq
  * h_T( s ) \leq h_{LP}( s ) \f$, the value of the continuous relaxation in
  * \f$ s \f$; an infinite distance proves the relaxation infeasible in
  * \f$ s \f$. Throws std::logic_error for the other structures (those over
  * a horizon, the copy of the state of set_state_copy() included) and if
  * the abstract constraints have not been generated, and
  * NegativeReducedCost, a std::logic_error, if an arc of infinite capacity
  * has \f$ d_a < -10^{-6} \max\{ 1 , |C_a| + |\pi_i( p )| +
  * |\pi_i( q )| + |\kappa_\ell| \} \f$. */

 void get_dual_distances( Index i , std::vector< double > & d ) const;

 /// whether kTimeExpanded has the future cost [see set_future_cost()]
 [[nodiscard]] bool has_future_cost( void ) const { return( f_future ); }

 /// whether the state is copied [see set_state_copy()]
 [[nodiscard]] bool has_state_copy( void ) const { return( f_scopy ); }

 /// the PlanningBlock of the stage, the sub-Block of a PlanningBlock with
 /// the copy of the state [see set_state_copy()], nullptr if none
 [[nodiscard]] PlanningBlock * get_stage_Block( void ) const
  { return( f_inner ); }

 /// the size of the state of a stage, the sum of the sizes of the domains
 [[nodiscard]] Index get_state_size( void ) const;

 /// the row of the component ( v , d ) of the initial state: the flow
 /// conservation row of the node of value d of variable v at step 0, whose
 /// sides are minus that component, or with the copy of the state the row
 /// z_{v,d} = 0, whose sides are the component, and nullptr for the last
 /// value of v [see set_state_copy()]; the abstract constraints must have
 /// been generated
 [[nodiscard]] FRowConstraint * get_state_row( Index v , Index d ) const;

 /// the flow on the arc into the sink from value d of variable v at the
 /// last step, i.e., the component ( v , d ) of the final state
 [[nodiscard]] ColVariable * get_end_state_var( Index v , Index d ) const {
  if( f_inner )
   return( f_inner->get_end_state_var( v , d ) );
  return( get_flow( v )->i2p_x( v_sink.at( v ) + d ) );
  }

 /// the flow on the arc from the source to value d of variable v at step 0,
 /// z_{v,d}, in the PlanningBlock of a stage with the copy of the state
 [[nodiscard]] ColVariable * get_source_var( Index v , Index d ) const {
  if( f_inner )
   return( f_inner->get_source_var( v , d ) );
  return( get_flow( v )->i2p_x( v_src.at( v ) + d ) );
  }

 /// the PolyhedralFunctionBlock of the future cost, nullptr if none
 [[nodiscard]] PolyhedralFunctionBlock * get_future_cost_Block( void ) const
  { return( f_inner ? f_inner->get_future_cost_Block() : f_PFB ); }

 /// the design costs of the operators, empty if there are none
 [[nodiscard]] const std::vector< double > & get_design_costs( void ) const {
  return( v_DCost );
  }

 /// the design Variable of operator o; throws std::logic_error if there is
 /// none
 [[nodiscard]] ColVariable & get_z( Index o ) const {
  if( ( ! v_Z ) || ( o >= v_Z->size() ) )
   throw( std::logic_error( "PlanningBlock::get_z: no such Variable" ) );
  return( ( *v_Z )[ o ] );
  }

 /// the center of the current kStar, empty with another structure
 [[nodiscard]] const std::vector< Index > & get_star_center( void ) const {
  return( v_center );
  }

 /// the AbstractBlock of the counts or of the operators per step, nullptr
 /// with kStar
 [[nodiscard]] AbstractBlock * get_operator_Block( void ) const {
  return( f_YB );
  }

 /// the Variable of operator o: Y_o with kStatic and kGroups, x_{o,t}
 /// otherwise; throws std::logic_error if there is none
 [[nodiscard]] ColVariable & get_x( Index o , Index t = 0 ) const {
  if( ( o >= get_NOps() ) || ( ( o + t * get_NOps() ) >= v_x.size() ) )
   throw( std::logic_error( "PlanningBlock::get_x: no such Variable" ) );
  return( *v_x[ o + t * get_NOps() ] );
  }

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

 /// the counts of the operators in the current solution of the sub-Block
 /** With kStatic and kGroups, the values of the \f$ Y_o \f$; otherwise,
  * the sums over the steps of the \f$ x_{o,t} \f$. Throws std::logic_error if
  * there is no structure or the Variable have not been generated. */

 [[nodiscard]] std::vector< double > get_counts( void ) const;

 /// the plan in the current solution of kTimeExpanded or kStar
 /** The operators \f$ o \f$ with \f$ x_{o,t} \geq 1/2 \f$, step by step
  * (with kStar, those of one step can be applied in any order); the
  * solution is assumed to be integer. Throws std::logic_error if the
  * structure is not over a horizon or the Variable have not been
  * generated. */

 [[nodiscard]] std::vector< Index > get_plan( void ) const;

 /// tells whether operator \p o applies to the state \p s
 /** True if \p o is available, its prevail conditions hold in \p s
  * (one value per variable, an extended state with axioms [see
  * evaluate_axioms()]) and so do the values its effects require. */

 [[nodiscard]] bool applicable( Index o , const std::vector< Index > & s )
  const {
  if( ( o >= get_NOps() ) || ( ! v_Avail[ o ] ) )
   return( false );
  const auto & op = v_Ops[ o ];
  for( const auto & [ w , d ] : op.f_prevail )
   if( s[ w ] != d )
    return( false );
  for( const auto & e : op.f_effect )
   if( ( e.f_pre >= 0 ) && ( s[ e.f_var ] != Index( e.f_pre ) ) )
    return( false );
  return( true );
  }

 /// applies operator \p o to the state \p s, in place
 /** Sets the variables of the effects of \p o that fire in \p s to their
  * new values, the last effect on a variable winning, with no check [see
  * applicable() and the class comments]; with axioms, \p s is an extended
  * state, and so is the result, the axioms being evaluated after the
  * effects [see evaluate_axioms()]. */

 void apply_op( Index o , std::vector< Index > & s ) const {
  const auto & op = v_Ops[ o ];
  if( ! f_condeff ) {
   for( const auto & e : op.f_effect )
    s[ e.f_var ] = e.f_post;
   evaluate_axioms( s );
   return;
   }
  // the conditions are read in s as it was before o
  std::vector< std::pair< Index , Index > > chg;
  for( const auto & e : op.f_effect )
   if( std::all_of( e.f_cond.begin() , e.f_cond.end() ,
		    [ & ]( const Prevail & c ) {
		     return( s[ c.first ] == c.second ); } ) )
    chg.emplace_back( e.f_var , e.f_post );
  for( const auto & [ v , q ] : chg )
   s[ v ] = q;
  evaluate_axioms( s );
  }

 /// tells whether the state \p s (an extended one with axioms) agrees
 /// with the goal
 [[nodiscard]] bool is_goal( const std::vector< Index > & s ) const {
  for( const auto & [ v , d ] : v_Goal )
   if( s[ v ] != d )
    return( false );
  return( true );
  }

 /// tells whether \p plan is a plan of the task, and gives its cost
 /** Applies the operators of \p plan from the initial state, checking that
  * each is available and that its prevail conditions and the values its
  * effects require hold, and then checks the goal and that no operator is
  * applied more times than its budget [see set_operator_budgets()], all in the
  * extended states with axioms [see the class comments]. If it returns true
  * and \p cost is not nullptr, *cost is the cost of the plan. */

 [[nodiscard]] bool is_plan( const std::vector< Index > & plan ,
			     double * cost = nullptr ) const;

 /// writes the solution that \p plan induces into the current structure
 /** Writes into the Variable of the sub-Block the solution that the plan
  * \p plan induces: the counts of its operators (kStatic and kGroups) or the
  * operators of each step (kTimeExpanded and kStar, which need the plan to
  * have at most get_horizon() operators), and in each MCFBlock the flow that
  * the values of its variables follow (and, with kStar, the copies of the
  * values of the center); with axioms the plan is followed in the
  * extended states, the flow of a derived variable staying at its default
  * [see the class comments]. Throws std::invalid_argument if \p plan is
  * not a plan [see is_plan()] or is too long, and std::logic_error if
  * there is no structure or the Variable have not been generated. */

 void set_plan_solution( const std::vector< Index > & plan );

 /// returns a Solution of the whole tree of sub-Block
 /** Returns, as AbstractBlock does, a ColVariableSolution of the values of
  * the Variable of the PlanningBlock and of its sub-Block, or with a
  * SimpleConfiguration< int > \p solc (or the f_solution_Configuration of
  * the BlockConfig) of value 1 a RowConstraintSolution of the duals of the
  * rows, and of value 2 a ColRowSolution of both; it has read() them
  * unless \p emptys is true. A LagBFunction asks for it of its inner
  * Block. */

 Solution * get_Solution( Configuration * solc = nullptr ,
			  bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR CHANGING THE DATA -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the task
 *
 * The methods of this section change the task, and, if the sub-Block of the
 * structure have been built, the sub-Block with it, by the methods of
 * MCFBlock (which get \p issueMod and \p issueAMod as they are) and by
 * changing the Variable, the bounds and the Objective of the AbstractBlock
 * of the operators (with \p issueAMod) [see the class comments]. They have
 * the parameter type lists of the methods factory [see Block], in which
 * they are registered as "PlanningBlock::<name>" [see
 * static_initialization()], so that, e.g., a StochasticBlock can apply a
 * scenario to the PlanningBlock: the first argument holds the new values,
 * the h-th for the h-th variable or operator of the Range or the Subset,
 * and must be at least as long as it; the Subset, which must have no
 * repeated element, is consumed, and the bool says whether it is ordered.
 * If \p issueMod says so [see Observer::issue_pmod()], a
 * PlanningBlockRngdMod or a PlanningBlockSbstMod is issued, whose type says
 * what has changed and whose Range or Subset which variables or operators;
 * nothing is issued if nothing changes. Each method throws
 * std::invalid_argument if an index or a value is not valid, having changed
 * nothing.
 *  @{ */

 /// changes the initial value of the variables in \p rng
 /** The initial value of variable v becomes NInit[ v - rng.first ]: in the
  * MCFBlock of each factor of v, the unit of supply moves to the node of
  * the new initial state (at step 0 over a horizon) [see
  * MCFBlock::chg_dfcts()], by one change per factor for all its variables.
  * The abstract Modification, which change only the sides of rows (those
  * of the landmark rows included, unless a landmark never met before adds
  * a row [see set_landmark_rows()]), are packed in one channel, and the
  * physical ones in another, so that a Solver sees the whole change as one
  * group of new right-hand sides. The value of a derived variable is not
  * free [see the class comments]: giving it one other than its default
  * throws std::invalid_argument, and giving it the default changes
  * nothing. */

 void chg_init( MF_int_sp NInit , Range rng ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the initial value of the variables in \p nms
 void chg_init( MF_int_sp NInit , Subset && nms , bool ordered = false ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the goal value of the variables in \p rng
 /** The goal value of variable v becomes NGoal[ v - rng.first ], and if
  * this is -1 the variable leaves the goal: in the MCFBlock of each factor
  * of v, the arcs into the sink from the nodes that agree with the goal are
  * opened and the others closed [see MCFBlock::close_arcs() and
  * MCFBlock::open_arcs()]. The variable may be derived, and then its goal
  * value is one of the facts that the flows drop [see the class
  * comments]. */

 void chg_goal( MF_int_sp NGoal , Range rng ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the goal value of the variables in \p nms
 void chg_goal( MF_int_sp NGoal , Subset && nms , bool ordered = false ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the costs of the operators in \p rng
 /** The cost of operator o becomes NCost[ o - rng.first ], which must be
  * finite and nonnegative: the coefficients of the x of o in the Objective
  * that holds them change [see LinearFunction::modify_coefficients()], and
  * with no time index and a bound \f$ \bar{C} \f$ on the optimal cost also
  * the bound \f$ U_o \f$ of the count and the capacities of the arcs of o
  * [see the class comments and MCFBlock::chg_ucaps()]; \f$ \bar{C} \f$ is
  * assumed to stay a bound with the new costs. */

 void chg_costs( MF_dbl_sp NCost , Range rng ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the costs of the operators in \p nms
 void chg_costs( MF_dbl_sp NCost , Subset && nms , bool ordered = false ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// enables the operators in \p rng
 /** The operators are available again: their Variable are no longer fixed
  * and their arcs are opened [see MCFBlock::open_arcs()]. */

 void open_ops( Range rng ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// enables the operators in \p nms
 void open_ops( Subset && nms , bool ordered = false ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// disables the operators in \p rng
 /** The operators are no longer available: their Variable are fixed to 0
  * and their arcs are closed [see MCFBlock::close_arcs()]. */

 void close_ops( Range rng ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// disables the operators in \p nms
 void close_ops( Subset && nms , bool ordered = false ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the design costs of the operators in \p rng
 /** The design cost of operator o becomes NDCost[ o - rng.first ], which
  * must be finite and nonnegative: the coefficient of \f$ z_o \f$ in the
  * Objective of the AbstractBlock of the operators changes. The
  * PlanningBlock must have design costs [see set_design_costs()],
  * otherwise std::logic_error is thrown. */

 void chg_design_costs( MF_dbl_sp NDCost , Range rng ,
			ModParam issueMod = eNoBlck ,
			ModParam issueAMod = eNoBlck );

 /// changes the design costs of the operators in \p nms
 void chg_design_costs( MF_dbl_sp NDCost , Subset && nms ,
			bool ordered = false , ModParam issueMod = eNoBlck ,
			ModParam issueAMod = eNoBlck );

 /// changes the budgets of the operators in \p rng
 /** The budget of operator o becomes NBudget[ o - rng.first ], a
  * nonnegative integer or \f$ +\infty \f$ [see set_operator_budgets()]:
  * with no time index the bound \f$ U_o \f$ of the count, the capacities
  * of the arcs of o and the big-M of its design and visit rows change with
  * it, as with chg_costs(). If the PlanningBlock has no budgets, they are
  * all \f$ +\infty \f$ before the change; a structure over a horizon
  * throws std::logic_error if a budget becomes finite. */

 void chg_operator_budgets( MF_dbl_sp NBudget , Range rng ,
			    ModParam issueMod = eNoBlck ,
			    ModParam issueAMod = eNoBlck );

 /// changes the budgets of the operators in \p nms
 void chg_operator_budgets( MF_dbl_sp NBudget , Subset && nms ,
			    bool ordered = false ,
			    ModParam issueMod = eNoBlck ,
			    ModParam issueAMod = eNoBlck );

 /// sets the availability of the operators in \p rng
 /** Operator o is enabled if NAvail[ o - rng.first ] is 1 and disabled if
  * it is 0 [see open_ops() and close_ops()], any other value throwing: this
  * is the setter of the availability with data, which a scenario can apply
  * through the methods factory, the mirror of get_available(). */

 void chg_available( MF_int_sp NAvail , Range rng ,
		     ModParam issueMod = eNoBlck ,
		     ModParam issueAMod = eNoBlck );

 /// sets the availability of the operators in \p nms
 void chg_available( MF_int_sp NAvail , Subset && nms , bool ordered = false ,
		     ModParam issueMod = eNoBlck ,
		     ModParam issueAMod = eNoBlck );

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR READING THE DATA BACK --------------------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the data back
 *
 * The getters mirroring the setters above, with the parameter type lists of
 * the methods factory, where they are registered under the same names
 * "PlanningBlock::get_<name>": the h-th value is written into the h-th
 * element of the span, which must be at least as long as the Range or the
 * Subset, and an index out of range throws std::invalid_argument. They read
 * the data of the task alone, never a solution, and hence they can be
 * called in any state.
 *  @{ */

 /// writes the initial values of the variables in \p rng
 void get_init( MF_int_msp Init , Range rng ) const;

 /// writes the initial values of the variables in \p nms
 void get_init( MF_int_msp Init , c_Subset & nms , bool ordered = false )
  const;

 /// writes the goal values of the variables in \p rng, -1 if not in it
 void get_goal( MF_int_msp Goal , Range rng ) const;

 /// writes the goal values of the variables in \p nms, -1 if not in it
 void get_goal( MF_int_msp Goal , c_Subset & nms , bool ordered = false )
  const;

 /// writes the costs of the operators in \p rng
 void get_costs( MF_dbl_msp Cost , Range rng ) const;

 /// writes the costs of the operators in \p nms
 void get_costs( MF_dbl_msp Cost , c_Subset & nms , bool ordered = false )
  const;

 /// writes the design costs of the operators in \p rng, 0 if there are
 /// none
 void get_design_costs( MF_dbl_msp DCost , Range rng ) const;

 /// writes the design costs of the operators in \p nms, 0 if there are
 /// none
 void get_design_costs( MF_dbl_msp DCost , c_Subset & nms ,
			bool ordered = false ) const;

 /// writes the budgets of the operators in \p rng, \f$ +\infty \f$ if
 /// there are none
 void get_operator_budgets( MF_dbl_msp Budget , Range rng ) const;

 /// writes the budgets of the operators in \p nms, \f$ +\infty \f$ if
 /// there are none
 void get_operator_budgets( MF_dbl_msp Budget , c_Subset & nms ,
			    bool ordered = false ) const;

 /// writes 1 for the operators in \p rng that are available, 0 otherwise
 void get_available( MF_int_msp Avail , Range rng ) const;

 /// writes 1 for the operators in \p nms that are available, 0 otherwise
 void get_available( MF_int_msp Avail , c_Subset & nms ,
		     bool ordered = false ) const;

/** @} ---------------------------------------------------------------------*/
/*-------------------- Methods for checking the Block ----------------------*/
/*--------------------------------------------------------------------------*/

 /// tells whether the current solution satisfies all the Constraint
 /** Checks the sub-Block [see Block::is_feasible()] and the rows that the
  * PlanningBlock and its AbstractBlock hold, each within the absolute
  * violation 1e-6, which is the default; a SimpleConfiguration< double >
  * \p fsbc gives another one. \p useabstract is passed to the sub-Block.
  * With no structure it returns true. */

 bool is_feasible( bool useabstract = false ,
		   Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for R3 Blocks
 *
 * The only R3 Block of a PlanningBlock is its copy (\p r3bc == nullptr,
 * anything else throws): a PlanningBlock with the same task, the same
 * availability of the operators and the same structure, groups and center
 * included, whose sub-Block are therefore in the same positions and whose
 * Variable and rows are in the same order.
 *  @{ */

 /// returns the copy of the PlanningBlock, possibly into \p base
 Block * get_R3_Block( Configuration * r3bc = nullptr ,
		       Block * base = nullptr , Block * father = nullptr )
  override;

 /// returns the copy of the PlanningBlock with a clone of its BlockConfig
 /** Returns the copy of get_R3_Block(), owning a clone of the BlockConfig
  * of this PlanningBlock if it has one. The clone is not apply()-ed, which
  * would decide the structure again from the BlockConfig [see
  * Block::set_BlockConfig()]: the copy keeps the structure and the options
  * of this PlanningBlock as they are, also when they have been changed
  * after the BlockConfig was applied, while its abstract representation and
  * its Solver read the other parts of the BlockConfig (say, the continuous
  * relaxation of the f_static_variables_Configuration). */

 [[nodiscard]] PlanningBlock * get_configured_copy( void ) const;

 /// maps back the solution from a copy to this PlanningBlock
 /** Maps back the values of the Variable and the duals of the rows of the
  * copy \p R3B, and of the MCFBlock [see MCFBlock::map_back_solution()];
  * a SimpleConfiguration< int > \p solc of value 1 maps the primal
  * solution alone, of value 2 the dual one alone, and anything else both.
  * The abstract representation must have been generated in both, or
  * std::logic_error is thrown. */

 void map_back_solution( Block * R3B , Configuration * r3bc = nullptr ,
			 Configuration * solc = nullptr ) override;

 /// maps the solution of this PlanningBlock to a copy
 /** The converse of map_back_solution(). */

 void map_forward_solution( Block * R3B , Configuration * r3bc = nullptr ,
			    Configuration * solc = nullptr ) override;

 /// maps a Modification of this PlanningBlock to a copy
 /** Maps to the copy \p R3B the physical Modification of this
  * PlanningBlock, i.e., the PlanningBlockRngdMod and PlanningBlockSbstMod,
  * by calling on the copy the same method with the current data of this
  * PlanningBlock, inside GroupModification as well; an NBModification loads
  * the whole task, and the structure, into the copy again. The
  * Modification of the sub-Block are passed to them as Block does [see
  * Block::map_forward_Modification()], and since the methods of the copy
  * have already changed its sub-Block, those that a method of this
  * PlanningBlock has issued find them changed and change nothing. Abstract
  * Modification are not mapped, every change of the PlanningBlock issuing
  * a physical one; false is returned for them and for any other
  * Modification. */

 bool map_forward_Modification( Block * R3B , c_p_Mod mod ,
				Configuration * r3bc = nullptr ,
				ModParam issuePMod = eNoBlck ,
				ModParam issueAMod = eModBlck ) override;

/** @} ---------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*---------- METHODS FOR LOADING, PRINTING & SAVING THE PlanningBlock ------*/
/*--------------------------------------------------------------------------*/

 /// extends Block::serialize( netCDF::NcGroup )
 /** Extends Block::serialize( netCDF::NcGroup ) to the format of
  * PlanningBlock [see the class comments]; the names of the operators are
  * not saved. */

 void serialize( netCDF::NcGroup & group ) const override;

 /// prints the PlanningBlock on an ostream with the given verbosity

 void print( std::ostream & output , char vlvl = 0 ) const override;

 /// writes the task as it is now in the output.sas format of Fast Downward
 /** Writes the task, with its current initial state, goal and costs, in
  * the format that load() reads (version 3, with the costs of the
  * operators): the variables are named var<v> and their values v<v>=<d>,
  * the operators o<o>, o being the index of the operator in this
  * PlanningBlock, so that a plan found on the file is read back by the
  * names; the disabled operators are left out, and so are those of budget 0
  * [see set_operator_budgets()]. The conditional effects, the axiom layers and
  * the rules are written as they are, the default of a derived variable being
  * its initial value. The costs are those of the operators times \p scale,
  * which must give integers (the format has no others), and no other budget
  * may be finite (the format has none); throws std::invalid_argument
  * otherwise. */

 void write_sas( std::ostream & output , double scale = 1 ) const;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS -----------------------------*/
/*--------------------------------------------------------------------------*/

 std::vector< Index > v_Domain;  ///< the size of the domain of each variable
 std::vector< Index > v_Init;    ///< the initial state
 std::vector< Prevail > v_Goal;  ///< the goal
 std::vector< Operator > v_Ops;  ///< the operators
 bool f_condeff = false;         ///< whether some effect is conditional
 std::vector< int > v_Layer;     ///< the axiom layers, empty if none
 std::vector< Axiom > v_Axioms;  ///< the axioms
 std::vector< Index > v_axord;   ///< the axioms by layer, stable
 std::vector< Index > v_laybeg;  ///< where those of each layer start
 std::vector< bool > v_Avail;    ///< whether each operator is available
 std::vector< double > v_DCost;  ///< the design costs, empty if none
 std::vector< double > v_Budget; ///< the budgets, empty if none
 bool f_future = false;          ///< whether there is a future cost
 bool f_scopy = false;           ///< whether the state is copied
 bool f_source = false;          ///< whether the state comes from a source
 double f_gpen = 0;              ///< the penalty of the goal, 0 if hard

 int f_structure;  ///< the structure_type
 Index f_horizon;  ///< the horizon T of kTimeExpanded
 double f_bound;   ///< the bound on the optimal cost of kStatic

 std::vector< std::vector< Index > > v_groups_set;  ///< set_variable_groups()
 Index f_sys = 0;       ///< the k of set_systematic_groups()
 bool f_lcomb = false;  ///< whether the labels are combined
 std::vector< Index > v_center_set;                ///< set_star_center()

 bool f_lmrows = false;        ///< whether there are landmark rows
 bool f_visits = false;        ///< whether there are visit rows
 bool f_cover = false;         ///< whether the systematic groups are covered
 bool f_h2 = false;            ///< whether the task is pruned by h^2
 double f_h2time = 10;         ///< the time of the pruning, in seconds
 double f_h2mem = 256;         ///< the memory of the pruning, in MiB
 bool f_pruned = false;        ///< whether the task has been pruned
 std::vector< Index > v_orig;    ///< the original index of each operator
 std::vector< Index > v_pruned;  ///< the operators removed by the pruning
 Index f_h2mutex = 0;          ///< the mutexes found by the pruning
 Index f_h2unr = 0;            ///< the facts in no relevant state

 bool f_h2dis = false;  ///< whether the graphs are disambiguated by h^2
 bool f_bisim = false;  ///< whether the graphs are shrunk by bisimulation
 bool f_pairs = false;  ///< whether there are pair rows
 double f_peps = 1e-6;  ///< the violation of a new pair row

 /// the mutexes of the last prune_task(), shared with the copies, kept
 /// for the disambiguation
 std::shared_ptr< const PlanningH2 > f_h2mx;

 /// the rule of kChoose [see set_structure()]
 double f_cratio = 1.2;
 double f_carcs = 2e5;   ///< see f_cratio
 double f_ctime = 0.5;   ///< see f_cratio

 PlanningLMCut * f_lmcut = nullptr;  ///< the LM-cut heuristic, if built

 std::list< FRowConstraint > v_lmrow;  ///< the landmark rows

 /// the landmarks of the rows, in the order of v_lmrow
 std::vector< std::vector< Index > > v_lmset;

 /// the position of each landmark in v_lmset
 std::map< std::vector< Index > , Index > m_lmidx;

 std::vector< FRowConstraint * > v_lmptr;  ///< the rows, as v_lmset

 std::vector< char > v_lmon;  ///< whether each row has left-hand side 1

 std::vector< Index > v_lmact;  ///< the rows with left-hand side 1

 std::list< FRowConstraint > v_trow;      ///< the transport rows
 std::vector< TransportCut > v_tcut;      ///< their cuts, as v_trow
 std::vector< FRowConstraint * > v_tptr;  ///< the rows, as v_tcut
 std::set< TransportCut > s_tcut;         ///< the cuts of v_tcut

 /// a pair of a fact u = b and a variable v of the transport rows, with
 /// the operators of s_a and t_a [see separate_transport_rows()]
 struct TransportPair {
  Index f_u;  ///< the variable of the fact
  Index f_b;  ///< the value of the fact
  Index f_v;  ///< the variable that carries it
  std::vector< std::pair< Index , Index > > v_src;  ///< ( o , a ) of s_a
  std::vector< std::pair< Index , Index > > v_snk;  ///< ( o , a ) of t_a
  };

 /// the pairs of the transport rows, computed at the first separation and
 /// valid until a new task is loaded or pruned
 std::vector< TransportPair > v_tpair;
 bool f_tpair = false;  ///< whether v_tpair has been computed

 /// the place in v_tpair of each ( u , b , v )
 std::map< std::array< Index , 3 > , Index > m_tpair;

 /// a pair row [see generate_dynamic_constraints()]: the group, the
 /// coefficients c'_o of the operators and the distance to the sink from
 /// each assignment to the group under c', +infinity if none
 struct PairRow {
  std::vector< Index > f_vars;                      ///< the group
  std::vector< std::pair< Index , double > > f_coef;  ///< ( o , c'_o )
  std::vector< double > f_dist;                     ///< d_g^{c'}( n )
  };

 std::list< FRowConstraint > v_prow;      ///< the pair rows
 std::vector< PairRow > v_pcut;           ///< their data, as v_prow
 std::vector< FRowConstraint * > v_pptr;  ///< the rows, as v_pcut

 /// the effects ( o , p , q ) on each variable, for e_S [see v_tpair]
 std::vector< std::vector< std::array< int , 3 > > > v_veff;

 AbstractBlock * f_YB;  ///< the AbstractBlock of the operators
 AbstractBlock * f_center = nullptr;  ///< the AbstractBlock of the center

 /// the containers of Variable, rows and bounds given to the AbstractBlock,
 /// which do not delete them
 std::list< std::vector< ColVariable > > v_xstore;
 std::list< std::vector< FRowConstraint > > v_rstore;
 std::list< std::vector< BoxConstraint > > v_ubstore;

 /// the Variable of f_YB: Y_o, or x_{o,t} at o + t * NOps
 std::vector< ColVariable > * v_Y = nullptr;

 /// the PolyhedralFunctionBlock of the future cost, if any
 PolyhedralFunctionBlock * f_PFB = nullptr;

 /// the PlanningBlock of the stage, with the copy of the state
 PlanningBlock * f_inner = nullptr;

 /// the rows z_{v,d} = 0 of the copy of the state
 std::vector< FRowConstraint > * v_scrow = nullptr;

 /// the index of the first arc out of the source of each factor, if the
 /// state comes from a source
 std::vector< Index > v_src;

 /// the cost of the arc into the sink from node n of factor i
 [[nodiscard]] double goal_cost( Index i , Index n ) const;

 /// whether the structure has been built
 [[nodiscard]] bool is_built( void ) const
  { return( ( ! v_flow.empty() ) || f_inner ); }

 /// the design Variable z_o of f_YB, if there are design costs
 std::vector< ColVariable > * v_Z = nullptr;

 /// the upper bounds Y_o <= U_o of kStatic and kGroups, one per operator
 std::vector< BoxConstraint > * v_UB = nullptr;

 /// the rows Y_o <= U_o z_o, or x_{o,t} <= z_o, if there are design costs
 std::vector< FRowConstraint > * v_DRow = nullptr;

 /// the rows sum_o x_{o,t} <= 1 of kTimeExpanded
 std::vector< FRowConstraint > * v_step = nullptr;

 /// the Variable y and \bar{y} of the visit rows, in f_YB after the Y_o
 std::vector< ColVariable > * v_yvis = nullptr;

 std::vector< VisitVariable > v_vvar;  ///< the facts of v_yvis

 /// a visit row [see set_visit_rows()]: its kind, the fact ( v , d ) of
 /// its right-hand side, the place in v_yvis of its y and its operators
 struct VisitRow {
  enum : unsigned char {
   kVisit ,     ///< y_{v,d} - sum_{ops} Y_o <= [ s( v ) = d ]
   kNoRevisit , ///< sum_{ops} Y_o <= 1 - [ s( v ) = d ]
   kGroup ,     ///< sum_{ops} Y_o - y <= 0
   kEntry ,     ///< \bar{y}_{v,d} - sum_{ops} Y_o <= 0
   kReEntry ,   ///< sum_{ops} Y_o - \bar{y} <= [ s( v ) = d ]
   kBigM        ///< Y_o - U_o y <= 0, ops = { o }
   } f_kind;
  Index f_var;               ///< the variable v of the right-hand side
  Index f_value;             ///< its value d
  Index f_y;                 ///< the place of y in v_yvis, if any
  std::vector< Index > f_ops;  ///< the operators
  };

 std::vector< VisitRow > v_vdesc;  ///< the visit rows, built with v_yvis

 /// the places in v_vdesc of the rows Y_o <= U_o y of each operator
 std::vector< std::vector< Index > > v_vbigm;

 /// the visit rows, in the order of v_vdesc, once generated
 std::vector< FRowConstraint > * v_vrow = nullptr;

 FRealObjective f_Yobj;  ///< the Objective of f_YB

 /// the variables of each MCFBlock, and the radix of each of them in the
 /// number of a node (a node being an assignment to the variables)
 std::vector< std::vector< Index > > v_fvars;
 std::vector< std::vector< Index > > v_radix;  ///< see v_fvars

 /// the factors of each variable, by increasing index
 std::vector< std::vector< Index > > v_vfact;

 /// for each MCFBlock shrunk by bisimulation, the class of each assignment
 /// to its variables, empty otherwise
 std::vector< std::vector< Index > > v_class;

 /// the number of nodes of each MCFBlock that are states, 0 if not set
 std::vector< Index > v_nnodes;

 std::vector< MCFBlock * > v_flow;  ///< the MCFBlock, owned by the sub-Block

 /// the Variable of each operator: Y_o, or x_{o,t} at o + t * NOps
 std::vector< ColVariable * > v_x;

 /// where the coefficient of the x of an operator is in an Objective: that
 /// of x_{o,t} is the ( f_pos + t * f_stride )-th
 struct XPos {
  FRealObjective * f_obj = nullptr;
  Index f_pos = 0;
  Index f_stride = 0;
  };
 std::vector< XPos > v_xpos;  ///< the XPos of each operator

 /// for each operator o, the MCFBlock where it has arcs and, for each of
 /// them, the arcs of o in it (those of step 0 over a horizon)
 std::vector< std::vector< std::pair< Index , std::vector< Index > > > >
 v_arcs;

 /// for each entry of v_arcs, whether the linking row is <=, i.e., o may
 /// leave the node as it is
 std::vector< std::vector< bool > > v_le;

 /// for each entry of v_arcs of kStatic and kGroups, the index of the label
 /// of the operator in the graph of that factor
 std::vector< std::vector< Index > > v_labof;

 /// for each factor of kStatic and kGroups, its labels, each the operators
 /// that share its arcs
 std::vector< std::vector< std::vector< Index > > > v_lab;

 /// over a horizon, the number of the arcs of each step in each MCFBlock
 std::vector< Index > v_step_arcs;

 /// over a horizon, the arc keeping value d of the variable of the i-th
 /// MCFBlock at step 0
 std::vector< std::vector< Index > > v_keep;

 /// the first arc into the sink in each MCFBlock
 std::vector< Index > v_sink;

 std::vector< FRowConstraint > v_link;     ///< the linking rows
 std::vector< FRowConstraint > v_prevail;  ///< the prevail rows
 std::vector< FRowConstraint > v_rstep;    ///< the step rows of kStar
 std::vector< FRowConstraint > v_rcopy;    ///< the copy rows of kStar

 /// all the rows, these of this Block and those of the AbstractBlock
 std::vector< std::vector< FRowConstraint > * > v_rows;

 std::vector< Index > v_center;  ///< the center of kStar

 /// the Variable of kStar: the x of the master, x_{o,t} at
 /// loc( o ) + t * f_nmaster, and the copies, f_nmaster * T + k * T + t
 std::vector< ColVariable > v_rx;

 Index f_nmaster = 0;  ///< the number of operators of the master of kStar

 /// the Objective of this Block: that of the master with kStar, empty
 /// otherwise
 FRealObjective f_robj;

 FRealObjective f_cobj;  ///< the (empty) Objective of the center of kStar

 std::list< FRealObjective > v_lobj;  ///< the Objective of the leaves

 /// with kStar, the position of the sub-Block of the leaf of each variable,
 /// Inf< Index >() for the center
 std::vector< Index > v_leafblk;

 /// with kStar, the leaf of each operator, -1 for the master
 std::vector< int > v_owner;

 /// with kStar, the values ( w , d ) of the center that some operator of a
 /// leaf reads, the k-th having its copies, and their k
 std::vector< std::pair< Index , Index > > v_copy;
 std::map< std::pair< Index , Index > , Index > m_copy;  ///< see v_copy

 unsigned char AR;  ///< bit-wise coded: what abstract is there

 static constexpr unsigned char HasVar = 1;
 ///< first bit of AR == 1 if the Variable have been constructed
 static constexpr unsigned char HasObj = 2;
 ///< second bit of AR == 1 if the Objective has been constructed
 static constexpr unsigned char HasCns = 4;
 ///< third bit of AR == 1 if the Constraint have been constructed

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// deletes the structure, if any
 void clear_structure( void );

 /// deletes everything
 void guts_of_destructor( void );

 /// checks the data, throwing std::invalid_argument starting with \p prfx
 void check_data( const std::string & prfx ) const;

 /// the layers and the axioms of the task, with the order of the axioms
 /// by layer, after a load()
 void set_axioms( std::vector< int > && Layer , std::vector< Axiom > && Ax );

 /// evaluate_axioms() with some derived variable
 void eval_axioms( std::vector< Index > & s ) const;

 /// the variables of groups without the derived ones, the groups left
 /// empty removed
 [[nodiscard]] std::vector< std::vector< Index > > primary_groups(
		     std::vector< std::vector< Index > > && groups ) const;

 /// builds the sub-Block of the structure
 void build_structure( void );

 /// generates the landmark rows at the initial state
 void generate_landmark_rows( void );

 /// updates the landmark rows after a change of the data
 void update_landmark_rows( ModParam issueAMod );

 /// writes v_vvar and v_vdesc, and builds v_yvis in f_YB
 void build_visit_rows( void );

 /// generates the visit rows of v_vdesc
 void generate_visit_rows( void );

 /// the right-hand side of the visit row r with the current data
 [[nodiscard]] double visit_rhs( const VisitRow & r ) const;

 /// updates the right-hand sides of the visit rows that depend on the
 /// initial state after a change of it
 void update_visit_rows( ModParam issueAMod );

 /// updates what depends on the bounds U_o of the operators in ops after
 /// a change of their costs or budgets: the bounds of the counts, the
 /// big-M of the design and visit rows and the capacities of the arcs
 void update_bounds( c_Subset & ops , ModParam issueMod ,
		     ModParam issueAMod );

 /// computes v_tpair and v_veff, if not done yet
 void transport_pairs( void );

 /// the right-hand side of the transport row of c in the current state
 [[nodiscard]] double transport_rhs( const TransportCut & c ) const {
  return( ( ( v_Init[ c.f_u ] == c.f_b ) &&
	    std::binary_search( c.f_S.begin() , c.f_S.end() ,
				v_Init[ c.f_v ] ) ) ? 1 : 0 );
  }

 /// writes into row the transport row of c
 void transport_row( FRowConstraint & row , const TransportCut & c ) const;

 /// updates the right-hand sides of the transport rows after a change of
 /// the initial state
 void update_transport_rows( ModParam issueAMod );

 /// reads the options of the f_extra_Configuration [see set_structure()],
 /// the BlockSolverConfig of kChoose into \p bsc
 void read_options( Index & sys , bool & lcomb ,
		    BlockSolverConfig ** bsc );

 /// the structure kChoose takes [see set_structure()]
 [[nodiscard]] int choose_structure( Index sys , bool lcomb ,
				     double bound , BlockSolverConfig * bsc );

 /// the number of arcs of the graphs of the groups, the labels not
 /// combined; with conditional effects, those to the product of the values
 /// that the effects may give, at most one more than the conditional ones
 /// on a variable
 [[nodiscard]] double group_arcs( const std::vector< std::vector< Index > > &
				  groups ) const;

 /// the lower bound of the first Solver of \p bsc on a copy with
 /// structure \p st, and the seconds of its compute() in \p secs
 [[nodiscard]] double relaxation_bound( int st , Index sys , bool lcomb ,
					double bound , BlockSolverConfig * bsc ,
					double & secs ) const;

 /// builds the master and the leaves of kStar
 void build_star( void );

 /// the transitions of the operators in a graph with no time index, each
 /// a pair of assignments ( n , m ) [see group_transitions()]
 using Trans = std::vector< std::pair< Index , Index > >;

 /// the transitions in the graph of the group P with no time index
 /** Writes into \p trans, for each operator that changes some variable of
  * \p P, its arcs ( n , m ), n != m, between the assignments to \p P (the
  * k-th variable with the radix of the product of the domains of the
  * first k), into \p leo whether it may leave an assignment as it is, and
  * into \p sinkc the cost of the arc into the sink from each assignment;
  * with the disambiguation [see set_structure()] the arcs, the assignments
  * left as they are and the arcs into the sink that the h^2 mutexes
  * exclude are not there [see the class comments]. */
 void group_transitions( const std::vector< Index > & P ,
			 std::vector< Trans > & trans ,
			 std::vector< bool > & leo ,
			 std::vector< double > & sinkc ) const;

 /// builds the i-th MCFBlock with no time index
 MCFBlock * build_group_flow( Index i );

 /// the candidate groups of the pair rows [see
 /// generate_dynamic_constraints()]
 [[nodiscard]] std::vector< std::vector< Index > > pair_candidates( void )
  const;

 /// separates the most violated pair row of group P at the counts Y with
 /// the BlockSolverConfig bsc, false if none is violated by more than
 /// f_peps
 bool separate_pair_row( const std::vector< Index > & P ,
			 const std::vector< double > & Y ,
			 BlockSolverConfig * bsc , PairRow & row ) const;

 /// the distances of row.f_dist under the coefficients of row
 void pair_distances( PairRow & row ) const;

 /// the node of the assignment s in the graph of the group P, unshrunk
 [[nodiscard]] Index group_node( const std::vector< Index > & P ,
				 const std::vector< Index > & s ) const;

 /// the left-hand side of a pair row in the current initial state
 [[nodiscard]] double pair_lhs( const PairRow & row ) const {
  return( row.f_dist[ group_node( row.f_vars , v_Init ) ] );
  }

 /// updates the left-hand sides of the pair rows after a change of the
 /// initial state
 void update_pair_rows( ModParam issueAMod );

 /// builds the i-th MCFBlock over the horizon, of one variable
 MCFBlock * build_time_flow( Index i );

 /// whether the structure is over a horizon
 [[nodiscard]] bool is_timed( void ) const {
  return( ( f_structure == kTimeExpanded ) || ( f_structure == kStar ) );
  }

 /// the number of states, +infinity if it does not fit a double
 [[nodiscard]] double num_states( void ) const;

 /// the node of the i-th MCFBlock of the assignment s (at step 0)
 [[nodiscard]] Index node_of( Index i , const std::vector< Index > & s )
  const;

 /// the number of assignments to the variables of the i-th MCFBlock
 [[nodiscard]] Index factor_size( Index i ) const;

 /// the number of nodes of the i-th MCFBlock that are states: the
 /// classes if it is shrunk, else factor_size()
 [[nodiscard]] Index factor_nodes( Index i ) const {
  return( ( ( i < v_nnodes.size() ) && v_nnodes[ i ] ) ? v_nnodes[ i ]
                                                     : factor_size( i ) );
  }

 /// whether variable v is one of those of the i-th MCFBlock
 [[nodiscard]] bool in_factor( Index i , Index v ) const;

 /// whether node n of the i-th MCFBlock agrees with the goal, its derived
 /// facts dropped
 [[nodiscard]] bool agrees_with_goal( Index i , Index n ) const;

 /// with kStar, whether o changes some variable and only of the leaves
 [[nodiscard]] bool changes_leaves_only( Index o ) const;

 /// with kStar, the position in v_rx of the copy of ( w , d ) at step t
 [[nodiscard]] Index copy_index( Index w , Index d , Index t ) const;

 /// the pairs of variables that some operator links, one changing
 [[nodiscard]] std::vector< std::pair< Index , Index > > interactions( void )
  const;

 /// the default groups of kGroups [see the class comments]
 [[nodiscard]] std::vector< std::vector< Index > > default_groups( void )
  const;

 /// the default center of kStar [see the class comments]
 [[nodiscard]] std::vector< Index > default_center( void ) const;

 /// clears the structure if it is st, throwing if it cannot be
 void rebuild_if( int st , const std::string & prfx );

 /// the bound U_o of kStatic on the count of operator o
 [[nodiscard]] double count_bound( Index o ) const;

 /// the big-M of the design row of operator o: U_o if finite, else the
 /// number of states
 [[nodiscard]] double design_bound( Index o ) const;

 /// the goal value of variable v, -1 if it is not in the goal
 [[nodiscard]] int goal_of( Index v ) const;

 /// checks the Subset of operators, throwing starting with \p prfx
 void check_ops( const Subset & ops , const std::string & prfx ) const;

 /// opens or closes the operators in \p ops [see open_ops()], issuing a
 /// PlanningBlockRngdMod on \p rng if it is not nullptr
 void set_available( Subset && ops , bool avail , const Range * rng ,
		     ModParam issueMod , ModParam issueAMod );

 /// the core of chg_init(), on \p rng if it is not nullptr
 void set_init( MF_int_sp NInit , Subset && nms , const Range * rng ,
		ModParam issueMod , ModParam issueAMod );

 /// the core of chg_goal(), on \p rng if it is not nullptr
 void set_goal( MF_int_sp NGoal , Subset && nms , const Range * rng ,
		ModParam issueMod , ModParam issueAMod );

 /// the core of chg_design_costs(), on \p rng if it is not nullptr
 void set_dcosts( MF_dbl_sp NDCost , Subset && nms , const Range * rng ,
		  ModParam issueMod , ModParam issueAMod );

 /// the core of chg_costs(), on \p rng if it is not nullptr
 void set_costs( MF_dbl_sp NCost , Subset && nms , const Range * rng ,
		 ModParam issueMod , ModParam issueAMod );

 /// the core of chg_operator_budgets(), on \p rng if it is not nullptr
 void set_budgets( MF_dbl_sp NBudget , Subset && nms , const Range * rng ,
		   ModParam issueMod , ModParam issueAMod );

 /// issues the PlanningBlockMod of type \p type, on \p rng if it is not
 /// nullptr and on \p chg otherwise
 void issue_mod( int type , Subset && chg , const Range * rng ,
		 ModParam issueMod );

 /// copies the task and the structure into \p pb, a new copy
 void copy_into( PlanningBlock * pb ) const;

 /// registers the methods of the PlanningBlock in the methods factory
 static void static_initialization( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;  // insert PlanningBlock in the Block factory

/*--------------------------------------------------------------------------*/

 };  // end( class( PlanningBlock ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS PlanningBlockMod --------------------------*/
/*--------------------------------------------------------------------------*/
/// derived class from Modification for the changes of a PlanningBlock
/** Derived class from Modification for the changes of the physical
 * representation of a PlanningBlock: its type says what has changed, and
 * the derived classes PlanningBlockRngdMod and PlanningBlockSbstMod which
 * variables (eChgInit and eChgGoal) or which operators (the other types). */

class PlanningBlockMod : public Modification
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/
 /// the types of PlanningBlockMod

 enum PlanningBlock_mod_type {
  eChgInit = 0 ,  ///< the initial value of some variables has changed
  eChgGoal ,      ///< the goal value of some variables has changed
  eChgCost ,      ///< the costs of some operators have changed
  eOpenOps ,      ///< some operators have been enabled
  eCloseOps ,     ///< some operators have been disabled
  eChgDesign ,    ///< the design costs of some operators have changed
  eChgBudget      ///< the budgets of some operators have changed
  };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern]: the costs are the Objective, enabling
  * operators makes the feasible region grow and disabling them makes it
  * shrink, and a new initial state, goal or budget may change anything. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eChgCost ):
   case( eChgDesign ):
    return( ePhysObj );
   case( eOpenOps ):
    return( eModPhys | eRegnGrow | eObjDown );
   case( eCloseOps ):
    return( eModPhys | eRegnShrink | eObjUp );
   default:
    return( eModPhys | eEffAny );
   }
  }

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor: takes the PlanningBlock and the type

 PlanningBlockMod( PlanningBlock * const fblock , int type )
  : Modification( changes_of( type ) ) , f_Block( fblock ) ,
    f_type( type ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor, does nothing

 ~PlanningBlockMod() override = default;

/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
 /// returns the PlanningBlock the PlanningBlockMod refers to

 Block * get_Block( void ) const override { return( f_Block ); }

 /// returns the type of the PlanningBlockMod
 [[nodiscard]] int type( void ) const { return( f_type ); }

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/

 protected:

/*--------------------------- PROTECTED METHODS ----------------------------*/
 /// prints the type of the PlanningBlockMod

 void print( std::ostream & output ) const override {
  output << "PlanningBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eChgInit ):  output << "change initial state of "; break;
   case( eChgGoal ):  output << "change goal of "; break;
   case( eChgCost ):  output << "change costs of "; break;
   case( eOpenOps ):  output << "enable "; break;
   case( eCloseOps ): output << "disable "; break;
   case( eChgDesign ): output << "change design costs of "; break;
   case( eChgBudget ): output << "change budgets of "; break;
   default:           output << "type " << f_type << " of ";
   }
  }

 /// the noun of what the PlanningBlockMod changes
 [[nodiscard]] const char * what( void ) const {
  return( f_type <= eChgGoal ? "variables" : "operators" );
  }

/*---------------------------- PROTECTED FIELDS ----------------------------*/

 PlanningBlock * f_Block;  ///< the PlanningBlock it refers to

 int f_type;               ///< the type of the PlanningBlockMod

/*--------------------------------------------------------------------------*/

 };  // end( class( PlanningBlockMod ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS PlanningBlockRngdMod ------------------------*/
/*--------------------------------------------------------------------------*/
/// derived from PlanningBlockMod for the changes of a Range

class PlanningBlockRngdMod : public PlanningBlockMod
{
 public:

 /// constructor: takes the PlanningBlock, the type and the Range
 PlanningBlockRngdMod( PlanningBlock * const fblock , int type ,
		       Block::Range rng )
  : PlanningBlockMod( fblock , type ) , f_rng( rng ) {}

 /// destructor, does nothing
 ~PlanningBlockRngdMod() override = default;

 /// returns the Range of the variables or of the operators that changed
 [[nodiscard]] Block::c_Range & rng( void ) const { return( f_rng ); }

 protected:

 /// prints the PlanningBlockRngdMod
 void print( std::ostream & output ) const override {
  PlanningBlockMod::print( output );
  output << what() << " [ " << f_rng.first << " , " << f_rng.second
	 << " )" << std::endl;
  }

 Block::Range f_rng;  ///< the Range of what has changed

 };  // end( class( PlanningBlockRngdMod ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS PlanningBlockSbstMod ------------------------*/
/*--------------------------------------------------------------------------*/
/// derived from PlanningBlockMod for the changes of a Subset

class PlanningBlockSbstMod : public PlanningBlockMod
{
 public:

 /// constructor: takes the PlanningBlock, the type and the Subset, which
 /// is consumed
 PlanningBlockSbstMod( PlanningBlock * const fblock , int type ,
		       Block::Subset && nms )
  : PlanningBlockMod( fblock , type ) , f_nms( std::move( nms ) ) {}

 /// destructor, does nothing
 ~PlanningBlockSbstMod() override = default;

 /// returns the variables or the operators that have changed, ordered
 [[nodiscard]] Block::c_Subset & nms( void ) const { return( f_nms ); }

 protected:

 /// prints the PlanningBlockSbstMod
 void print( std::ostream & output ) const override {
  PlanningBlockMod::print( output );
  output << f_nms.size() << " " << what() << std::endl;
  }

 Block::Subset f_nms;  ///< what has changed, ordered

 };  // end( class( PlanningBlockSbstMod ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS PlanningBlockChange ------------------------*/
/*--------------------------------------------------------------------------*/
/// a Change of the data of a PlanningBlock
/** A PlanningBlockChange holds a change of the task of a PlanningBlock,
 * which apply() makes by the method of the same type [see
 * PlanningBlockMod::PlanningBlock_mod_type]: the new initial values of
 * some variables (eChgInit), their new goal values, -1 taking them out of
 * the goal (eChgGoal), the new costs of some operators (eChgCost), their
 * new design costs (eChgDesign) or their new budgets (eChgBudget), and the
 * operators to enable (eOpenOps) or to disable (eCloseOps), the last two
 * with no values. A sequence of PlanningBlockChange is a sequence of related
 * planning tasks, which can be saved and read back.
 *
 * With doUndo, apply() returns the PlanningBlockChange that brings the data
 * back: the old values of what has changed, or the operators that have been
 * disabled or enabled, with the opposite type.
 *
 * In netCDF a PlanningBlockChange is a group with, besides the "type" of
 * every Change, the attribute "PlanningBlockChange_type" and the variables
 * "Index" and "Value" along the dimension "NumIndex" (the latter not there
 * for eOpenOps and eCloseOps). */

class PlanningBlockChange : public Change
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor: takes the type, the indices and the values, "consumed"

 explicit PlanningBlockChange( int type = -1 , Block::Subset && nms = {} ,
			       std::vector< double > && values = {} )
  : f_type( type ) , f_nms( std::move( nms ) ) ,
    f_values( std::move( values ) ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor, does nothing

 ~PlanningBlockChange() override = default;

/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
 /// applies the PlanningBlockChange, returning the undo if asked
 /** Applies the PlanningBlockChange to \p block, which must be a
  * PlanningBlock, passing \p issueMod and \p issueAMod to its method;
  * throws std::invalid_argument, having changed nothing, if the type, the
  * indices or the values are not valid. */

 Change * apply( Block * block , bool doUndo = false ,
		 ModParam issueMod = eNoBlck ,
		 ModParam issueAMod = eNoBlck ) override;

 /// reads the PlanningBlockChange out of a netCDF group
 void deserialize( const netCDF::NcGroup & group ) override;

 /// writes the PlanningBlockChange into a netCDF group
 void serialize( netCDF::NcGroup & group ) const override;

 using Change::serialize;  // keep the other serialize() visible

 /// returns the type, a PlanningBlockMod::PlanningBlock_mod_type
 [[nodiscard]] int type( void ) const { return( f_type ); }

 /// returns the indices of the variables or of the operators
 [[nodiscard]] Block::c_Subset & nms( void ) const { return( f_nms ); }

 /// returns the values (none for eOpenOps and eCloseOps)
 [[nodiscard]] const std::vector< double > & values( void ) const {
  return( f_values );
  }

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/

 protected:

 /// prints the PlanningBlockChange
 void print( std::ostream & output ) const override {
  output << "PlanningBlockChange[" << this << "]: type " << f_type << " , "
	 << f_nms.size() << " indices" << std::endl;
  }

 int f_type;                      ///< the type

 Block::Subset f_nms;             ///< the indices

 std::vector< double > f_values;  ///< the values

/*------------------------ PRIVATE PART OF THE CLASS -----------------------*/

 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( PlanningBlockChange ) )

/** @} end( group( PlanningBlock_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningBlock.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File PlanningBlock.h ------------------------*/
/*--------------------------------------------------------------------------*/
