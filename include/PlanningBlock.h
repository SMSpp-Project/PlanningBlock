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

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "OneVarConstraint.h"

#include <list>

#include <map>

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
 * its cost \f$ c( o ) \geq 0 \f$. A plan is a sequence of operators leading
 * from \f$ s_0 \f$ to a state that agrees with \f$ G \f$, and its cost, the
 * sum of those of its operators, is to be minimized. The task is load()-ed
 * from the file output.sas that the translator of Fast Downward writes out
 * of a PDDL task; conditional effects and axioms are not supported.
 *
 * Which tree of sub-Block the PlanningBlock has, if any, is chosen by
 * set_structure() [see structure_type]. All the trees but that of kStar
 * have the shape that LagrangianDualSolver requires: the father has no
 * Variable and no Objective, and its Constraint, all linear, are the rows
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
 *   their prevail conditions. With the bound \f$ \bar{C} \f$ on the cost of
 *   an optimal plan given to set_structure(), \f$ U_o = \lfloor \bar{C} /
 *   c( o ) \rfloor \f$ if \f$ c( o ) > 0 \f$, and the number of states
 *   otherwise; without it, \f$ U_o \f$ is the number of states for every
 *   operator. Some optimal plan satisfies either bound, since it need not
 *   visit a state twice, and the same \f$ U_o \f$ is the capacity of the
 *   arcs of \f$ o \f$. The bound keeps finite the Lagrangian function of
 *   the father at the multipliers that are not a cost partitioning, where
 *   it would be unbounded otherwise; if the number of states does not fit a
 *   double, there is none.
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
 *   operator links, so that no operator touches two leaves.
 *
 * An effect that sets the value it requires changes nothing, and it is
 * dealt with as a prevail condition. An operator that has been disabled
 * [see get_available() and close_ops()] has its Variable fixed to 0 and its
 * arcs closed.
 *
 * The netCDF format of a PlanningBlock has the dimensions NumVars, NumGoals,
 * NumOperators, NumPrevails and NumEffects, and the variables Domain and
 * Init (over NumVars), GoalVar and GoalVal (over NumGoals), Cost and
 * Available (over NumOperators), PrevailStart and EffectStart (over
 * NumOperators, the position of the first prevail condition and of the
 * first effect of each operator), PrevailVar and PrevailVal (over
 * NumPrevails), EffectVar, EffectPre and EffectPost (over NumEffects). */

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

 /// an effect: the variable, the value required (-1 for any) and the new one
 struct Effect {
  Index f_var;  ///< the variable changed
  int f_pre;    ///< the value it must have before, -1 for any
  Index f_post; ///< the value it has after
  };

 /// an operator of the task
 struct Operator {
  std::string f_name;               ///< the name, for printing a plan
  std::vector< Prevail > f_prevail; ///< the prevail conditions
  std::vector< Effect > f_effect;   ///< the effects
  double f_cost = 1;                ///< the cost, nonnegative
  };

 /// the structures the PlanningBlock can be given [see set_structure()]
 enum structure_type {
  kNoStructure = 0 ,  ///< no sub-Block
  kStatic = 2 ,       ///< flows with no time index and the counts
  kTimeExpanded = 3 , ///< flows over a horizon and the operators per step
  kGroups = 4 ,       ///< as kStatic, with flows over groups of variables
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
	    std::vector< Prevail > && Goal , std::vector< Operator > && Ops );

/*--------------------------------------------------------------------------*/
 /// loads the PlanningBlock out of an istream in the format of output.sas
 /** Loads the task out of \p input, in the format of the file output.sas
  * that the translator of Fast Downward writes (version 3); \p frmt is
  * ignored. With the metric 0 every operator costs 1. Conditional effects
  * and axioms throw std::invalid_argument, as does any syntax error. */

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
  * generated; the groups are forgotten when a new task is loaded. */

 void set_variable_groups( std::vector< std::vector< Index > > && groups );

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
  * \f$ [ 0 , 1 ] \f$, i.e., the problem is the continuous relaxation;
  * otherwise they are integer and binary, respectively. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generates the linking Constraint, and these of the sub-Block
 /** Generates the rows that link the sub-Block [see the class comments],
  * the Constraint of the AbstractBlock and these of the MCFBlock. */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override;

/*--------------------------------------------------------------------------*/
 /// generates the Objective of the sub-Block
 /** The PlanningBlock has no Objective of its own, the costs of the
  * operators being in the one of the AbstractBlock. */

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

 /// tells whether \p plan is a plan of the task, and gives its cost
 /** Applies the operators of \p plan from the initial state, checking that
  * each is available and that its prevail conditions and the values its
  * effects require hold, and then checks the goal. If it returns true and
  * \p cost is not nullptr, *cost is the cost of the plan. */

 [[nodiscard]] bool is_plan( const std::vector< Index > & plan ,
			     double * cost = nullptr ) const;

 /// writes the solution that \p plan induces into the current structure
 /** Writes into the Variable of the sub-Block the solution that the plan
  * \p plan induces: the counts of its operators (kStatic and kGroups) or the
  * operators of each step (kTimeExpanded and kStar, which need the plan to
  * have at most get_horizon() operators), and in each MCFBlock the flow that
  * the values of its variables follow (and, with kStar, the copies of the
  * values of the center). Throws std::invalid_argument if \p plan is not a
  * plan [see is_plan()] or is too long, and std::logic_error if there is no
  * structure or the Variable have not been generated. */

 void set_plan_solution( const std::vector< Index > & plan );

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR CHANGING THE DATA -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the task
 *
 * The methods of this section change the task, and, if the sub-Block of the
 * structure have been built, the sub-Block with it, by the methods of
 * MCFBlock (which get \p issueMod and \p issueAMod as they are) and by
 * changing the Variable, the bounds and the Objective of the AbstractBlock
 * of the operators (with \p issueAMod) [see the class comments]. If
 * \p issueMod says so [see Observer::issue_pmod()], a PlanningBlockMod is
 * issued, whose type says what has changed and whose Subset which
 * variables or operators; nothing is issued if nothing changes. The Subset
 * must have no repeated element; it is consumed. Each method throws
 * std::invalid_argument if an index or a value is not valid.
 *  @{ */

 /// changes the initial value of the variables in \p vars
 /** The initial value of variable vars[ i ] becomes vals[ i ]: in the
  * MCFBlock of that variable, the unit of supply moves to the node of the
  * new value (at step 0 with kTimeExpanded) [see MCFBlock::chg_dfcts()]. */

 void chg_init( Subset && vars , const std::vector< Index > & vals ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the goal value of the variables in \p vars
 /** The goal value of variable vars[ i ] becomes vals[ i ], and if this is
  * -1 the variable leaves the goal: in the MCFBlock of that variable, the
  * arc into the sink from the goal value is opened and the others are
  * closed, or all of them are opened if the variable is not in the goal
  * [see MCFBlock::close_arcs() and MCFBlock::open_arcs()]. */

 void chg_goal( Subset && vars , const std::vector< int > & vals ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// changes the costs of the operators in \p ops
 /** The cost of operator ops[ i ] becomes NCost[ i ], which must be finite
  * and nonnegative: the coefficients of the Objective of the AbstractBlock
  * change [see LinearFunction::modify_coefficients()], and with kStatic and
  * a bound \f$ \bar{C} \f$ on the optimal cost also the bounds
  * \f$ U_o \f$ of the counts and the capacities of the arcs of the
  * operators [see the class comments and MCFBlock::chg_ucaps()];
  * \f$ \bar{C} \f$ is assumed to stay a bound with the new costs. */

 void chg_costs( MF_dbl_sp NCost , Subset && ops ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// enables the operators in \p ops
 /** The operators in \p ops are available again: their Variable are no
  * longer fixed and their arcs are opened [see MCFBlock::open_arcs()]. */

 void open_ops( Subset && ops ,
		ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

 /// disables the operators in \p ops
 /** The operators in \p ops are no longer available: their Variable are
  * fixed to 0 and their arcs are closed [see MCFBlock::close_arcs()]. */

 void close_ops( Subset && ops ,
		 ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck );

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
/*---------- METHODS FOR LOADING, PRINTING & SAVING THE PlanningBlock ------*/
/*--------------------------------------------------------------------------*/

 /// extends Block::serialize( netCDF::NcGroup )
 /** Extends Block::serialize( netCDF::NcGroup ) to the format of
  * PlanningBlock [see the class comments]; the names of the operators are
  * not saved. */

 void serialize( netCDF::NcGroup & group ) const override;

 /// prints the PlanningBlock on an ostream with the given verbosity

 void print( std::ostream & output , char vlvl = 0 ) const override;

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
 std::vector< bool > v_Avail;    ///< whether each operator is available

 int f_structure;  ///< the structure_type
 Index f_horizon;  ///< the horizon T of kTimeExpanded
 double f_bound;   ///< the bound on the optimal cost of kStatic

 std::vector< std::vector< Index > > v_groups_set;  ///< set_variable_groups()
 std::vector< Index > v_center_set;                ///< set_star_center()

 AbstractBlock * f_YB;  ///< the AbstractBlock of the operators
 AbstractBlock * f_center = nullptr;  ///< the AbstractBlock of the center

 /// the containers of Variable, rows and bounds given to the AbstractBlock,
 /// which do not delete them
 std::list< std::vector< ColVariable > > v_xstore;
 std::list< std::vector< FRowConstraint > > v_rstore;
 std::list< std::vector< BoxConstraint > > v_ubstore;

 /// the Variable of f_YB: Y_o, or x_{o,t} at o + t * NOps
 std::vector< ColVariable > * v_Y = nullptr;

 /// the upper bounds Y_o <= U_o of kStatic and kGroups, one per operator
 std::vector< BoxConstraint > * v_UB = nullptr;

 /// the rows sum_o x_{o,t} <= 1 of kTimeExpanded
 std::vector< FRowConstraint > * v_step = nullptr;

 FRealObjective f_Yobj;  ///< the Objective of f_YB

 /// the variables of each MCFBlock, and the radix of each of them in the
 /// number of a node (a node being an assignment to the variables)
 std::vector< std::vector< Index > > v_fvars;
 std::vector< std::vector< Index > > v_radix;  ///< see v_fvars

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

 FRealObjective f_robj;  ///< the Objective of kStar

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

 /// builds the sub-Block of the structure
 void build_structure( void );

 /// builds the master and the leaves of kStar
 void build_star( void );

 /// builds the i-th MCFBlock with no time index
 MCFBlock * build_group_flow( Index i );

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

 /// whether variable v is one of those of the i-th MCFBlock
 [[nodiscard]] bool in_factor( Index i , Index v ) const;

 /// whether node n of the i-th MCFBlock agrees with the goal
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

 /// the goal value of variable v, -1 if it is not in the goal
 [[nodiscard]] int goal_of( Index v ) const;

 /// checks the Subset of operators, throwing starting with \p prfx
 void check_ops( const Subset & ops , const std::string & prfx ) const;

 /// opens or closes the operators in \p ops [see open_ops()]
 void set_available( Subset && ops , bool avail , ModParam issueMod ,
		     ModParam issueAMod );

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
 * its Subset which variables (eChgInit and eChgGoal) or which operators
 * (the other types). */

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
  eCloseOps       ///< some operators have been disabled
  };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern]: the costs are the Objective, enabling
  * operators makes the feasible region grow and disabling them makes it
  * shrink, and a new initial state or goal may change anything. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eChgCost ):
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
 /// constructor: takes the PlanningBlock, the type and the Subset

 PlanningBlockMod( PlanningBlock * const fblock , int type ,
		   Block::Subset && nms )
  : Modification( changes_of( type ) ) , f_Block( fblock ) ,
    f_type( type ) , f_nms( std::move( nms ) ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor, does nothing

 ~PlanningBlockMod() override = default;

/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
 /// returns the PlanningBlock the PlanningBlockMod refers to

 Block * get_Block( void ) const override { return( f_Block ); }

 /// returns the type of the PlanningBlockMod
 [[nodiscard]] int type( void ) const { return( f_type ); }

 /// returns the variables or the operators that have changed
 [[nodiscard]] const Block::Subset & subset( void ) const {
  return( f_nms );
  }

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/

 protected:

/*--------------------------- PROTECTED METHODS ----------------------------*/
 /// prints the PlanningBlockMod

 void print( std::ostream & output ) const override {
  output << "PlanningBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eChgInit ):  output << "change initial state of "; break;
   case( eChgGoal ):  output << "change goal of "; break;
   case( eChgCost ):  output << "change costs of "; break;
   case( eOpenOps ):  output << "enable "; break;
   case( eCloseOps ): output << "disable "; break;
   default:           output << "type " << f_type << " of ";
   }
  output << f_nms.size() << ( f_type <= eChgGoal ? " variables"
			                        : " operators" );
  }

/*---------------------------- PROTECTED FIELDS ----------------------------*/

 PlanningBlock * f_Block;  ///< the PlanningBlock it refers to

 int f_type;               ///< the type of the PlanningBlockMod

 Block::Subset f_nms;      ///< the variables or the operators

/*--------------------------------------------------------------------------*/

 };  // end( class( PlanningBlockMod ) )

/** @} end( group( PlanningBlock_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningBlock.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File PlanningBlock.h ------------------------*/
/*--------------------------------------------------------------------------*/
