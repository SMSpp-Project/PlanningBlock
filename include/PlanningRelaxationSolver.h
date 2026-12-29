/*--------------------------------------------------------------------------*/
/*--------------------- File PlanningRelaxationSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningRelaxationSolver, the RelaxationSolver
 * [see ChangeSolver.h] that lets an enumerative Solver (say,
 * BranchAndXSolver) search the plans of a PlanningBlock by their prefixes,
 * and for the class PlanningStepChange, the Change that applies one
 * operator to its initial state.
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

#ifndef __PlanningRelaxationSolver
 #define __PlanningRelaxationSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <map>
#include <memory>

#include "BlockSolverConfig.h"
#include "ChangeSolver.h"
#include "GlobalInformation.h"
#include "PlanningBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/** @defgroup PlanningRelaxationSolver_CLASSES Classes in
 *  PlanningRelaxationSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS PlanningStepChange ------------------------*/
/*--------------------------------------------------------------------------*/
/// the Change that applies an operator to the initial state, or undoes it
/** A PlanningStepChange is a PlanningBlockChange of type eChgInit [see
 * PlanningBlockMod] that also says which operator it applies: forward, the
 * new initial values of the variables are those that the operator gives
 * to the initial state, and backward (the undo) the old ones. A Solver that
 * follows a prefix of a plan (say, PlanningRelaxationSolver) reads the
 * operator and the direction to keep the prefix and its cost, while the
 * PlanningBlock only sees the new initial state and, if the operator has
 * a finite budget [see PlanningBlock::set_operator_budgets()], that budget
 * decreased by 1 forward and increased by 1 backward (forward with budget
 * 0 throws, and if the change of the budget throws the initial state is
 * restored); apply() with doUndo returns the PlanningStepChange of the
 * other direction. The undo adds 1 to the budget as it is when the undo
 * is applied: a budget changed from outside between a step and its undo
 * (say, from finite to +INF or back) is not tracked, which an enumerative
 * Solver never does. In netCDF it is a
 * PlanningBlockChange with the attributes "Operator" and "Forward". */

class PlanningStepChange : public PlanningBlockChange
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor: the operator, the direction, and the variables and their
 /// new initial values, "consumed"
 explicit PlanningStepChange( Block::Index op = 0 ,
			      bool forward = true , Block::Subset && nms = {} ,
			      std::vector< double > && values = {} )
  : PlanningBlockChange( PlanningBlockMod::eChgInit , std::move( nms ) ,
			 std::move( values ) ) ,
    f_op( op ) , f_forward( forward ) {}

 /// destructor, does nothing
 ~PlanningStepChange() override = default;

/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
 /// applies the PlanningStepChange, returning the undo if asked
 Change * apply( Block * block , bool doUndo = false ,
		 ModParam issueMod = eNoBlck ,
		 ModParam issueAMod = eNoBlck ) override;

 /// reads the PlanningStepChange out of a netCDF group
 void deserialize( const netCDF::NcGroup & group ) override;

 /// writes the PlanningStepChange into a netCDF group
 void serialize( netCDF::NcGroup & group ) const override;
 using Change::serialize;  // keep the other serialize() visible

 /// the operator
 [[nodiscard]] Block::Index op( void ) const { return( f_op ); }

 /// true if the operator is applied, false if it is undone
 [[nodiscard]] bool forward( void ) const { return( f_forward ); }

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
 protected:

 /// prints the PlanningStepChange
 void print( std::ostream & output ) const override {
  output << "PlanningStepChange[" << this << "]: "
	 << ( f_forward ? "apply " : "undo " ) << f_op << std::endl;
  }

 Block::Index f_op;  ///< the operator
 bool f_forward;     ///< true if it is applied

/*------------------------ PRIVATE PART OF THE CLASS -----------------------*/
 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( PlanningStepChange ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS PlanningRelaxationSolver ---------------------*/
/*--------------------------------------------------------------------------*/
/// the bound of the plans with a given prefix, and their branching
/** A PlanningRelaxationSolver is attached to a PlanningBlock whose initial
 * state is that reached by a prefix of a plan, of cost \f$ g \f$, from the
 * initial state of the task; the prefix is made by the PlanningStepChange
 * applied to it [see apply()], so that the PlanningBlock goes from a node
 * of the enumeration to another by changes of its initial state. compute()
 * bounds the cost of the plans with that prefix by
 *  \f[
 *    g + h( s ) \;,
 *  \f]
 * \f$ h( s ) \f$ being the lower bound of the inner Solver of the
 * PlanningBlock (rounded up if the costs of the operators are integer), the
 * Solver of the BlockSolverConfig of the file str_PRS_BSCfg (in additive
 * mode [see BlockSolverConfig::bsc_mode], since this Solver is registered
 * to the same PlanningBlock and must stay), which it reoptimizes from one
 * state to the next, e.g., the linear program of the
 * state equation or of the systematic groups [see
 * PlanningBlock::set_structure()], i.e., the optimal cost partitioning of
 * the state; with no str_PRS_BSCfg (the default) \f$ h( s ) = 0 \f$, and
 * the enumeration is a uniform-cost one. If the state agrees with the
 * goal, the prefix is a plan, of cost \f$ g \f$, and the node is solved
 * (the costs are nonnegative); if the inner Solver finds no plan from the
 * state, or no operator applies to it, the node is empty, i.e., compute()
 * returns kInfeasible with get_lb() = +INF, the bound by which an
 * enumerative Solver fences it (with no bound, an empty node would prove
 * nothing [see BranchAndXSolver]).
 *
 * branch() gives one PlanningStepChange for each available operator that
 * applies to the state, i.e., whose prevail conditions and preconditions
 * hold in it, and whose budget [see PlanningBlock::set_operator_budgets()] is
 * not 0: the plans with the prefix are those that go on with one of them, so
 * that the children partition the node. With axioms [see PlanningBlock], the
 * goal and the operators are tested on the extended state, and a
 * PlanningStepChange changes only the primary variables. The
 * PlanningStepChange of a child takes 1 from the finite budget of its
 * operator, so that the budgets of the PlanningBlock are those left to the
 * plans with the prefix.
 *
 * With intPRSTransp 1, a state reached by a prefix whose cost is larger
 * than that of another prefix reaching it seen before is an empty node: the
 * plans through it are no better than those through the other one, i.e.,
 * the duplicates of the graph of the states are pruned as A* does with its
 * CLOSED list, and a node so pruned is an empty one; with finite budgets a
 * state is the initial state together with the finite budgets left. The
 * table of the states is that of this Solver, i.e., of one worker of a
 * parallel enumeration. Such a node is not empty, but only dominated
 * under the current costs, so that this pruning is valid within one
 * solve only: it is not done when the flag
 * GlobalInformation::str_LocalFixingAllowed of the GlobalInformation [see
 * set_global_information()] is cleared, i.e., when the tree is retained
 * across changes of the data. */

class PlanningRelaxationSolver : public Solver , public RelaxationSolver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// the int parameters of the PlanningRelaxationSolver
 enum int_par_type_PRS {
  intPRSTransp = intLastAlgPar ,  ///< 1 to prune by the table of the states
  intLastAlgParPRS                ///< first new int parameter of derived
  };

 /// the string parameters of the PlanningRelaxationSolver
 enum str_par_type_PRS {
  str_PRS_BSCfg = strLastAlgPar ,  ///< BlockSolverConfig of the bound
  strLastAlgParPRS                 ///< first new string parameter of
                                   ///< derived classes
  };

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor, does nothing
 PlanningRelaxationSolver( void ) = default;

 /// destructor: detaches the inner Solver
 ~PlanningRelaxationSolver() override;

/*-------------------------- MANAGING THE Block ----------------------------*/
 /// sets the PlanningBlock: the prefix restarts empty
 void set_Block( Block * block ) override;

/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/

 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastAlgParPRS ) );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastAlgParPRS ) );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// bounds the plans with the current prefix [see the class comments]
 /** The PlanningBlock is read_lock()-ed, unless the identity of the Solver
  * owns it already [see Block::is_owned_by()], as long as it is read here,
  * and given back before the inner Solver is attached and run, since that
  * Solver locks it itself: kBlockLocked is returned if it cannot be. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/

 [[nodiscard]] OFValue get_lb( void ) override { return( f_lb ); }

 [[nodiscard]] OFValue get_ub( void ) override { return( f_ub ); }

 [[nodiscard]] bool has_var_solution( void ) override {
  return( f_ub < Inf< OFValue >() );
  }

 /// does nothing: the Variable of the PlanningBlock are those of the
 /// structure of the bound, over the state of the node, and the plan, if
 /// the prefix is one, is prefix()
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the prefix of the current node
 [[nodiscard]] const std::vector< Block::Index > & prefix( void ) const {
  return( v_prefix );
  }

 /// the cost of the prefix of the current node
 [[nodiscard]] double prefix_cost( void ) const { return( f_g ); }

 /// the number of the calls of compute() that the inner Solver has solved
 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_evals );
  }

/*------------------- METHODS OF THE RelaxationSolver ----------------------*/
 /// applies a Change: a PlanningStepChange moves the prefix as well
 Change * apply( Change * chg , bool doUndo = false ) override;

 /// one PlanningStepChange per applicable operator [see the class comments]
 std::vector< Change * > branch( void ) override;

 /// set the GlobalInformation, forgetting the cell read from the previous
 /** The cell of GlobalInformation::str_LocalFixingAllowed is looked up at
  * the first compute() that finds it, and read through a reference from
  * then on. */

 void set_global_information( GlobalInformation * gi ) override {
  RelaxationSolver::set_global_information( gi );
  f_lfa_cells.reset();
  f_lfa_cell = nullptr;
  }

 [[nodiscard]] OFValue get_true_ub( void ) override { return( f_ub ); }

 [[nodiscard]] bool has_true_var_solution( void ) override {
  return( has_var_solution() );
  }

 void get_true_var_solution( Configuration * solc = nullptr ) override {
  get_var_solution( solc );
  }

 [[nodiscard]] Solution * get_true_solution( Configuration * solc = nullptr )
  override {
  get_var_solution( solc );
  return( f_pb ? f_pb->get_Solution( solc , false ) : nullptr );
  }

/*-------------------------- HANDLING Modification -------------------------*/
 /// the Modification of the PlanningBlock are those of the Changes, which
 /// the inner Solver reads: none is kept here, but one of the goal, of the
 /// costs, of the operators available or of the budgets (other than those
 /// of a PlanningStepChange applied by apply()) makes the costs of the
 /// prefixes in the table of the states (intPRSTransp) no longer comparable
 /// with the new ones, and the table is emptied at the next compute()
 void add_Modification( sp_Mod & mod ) override;

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
 protected:

 /// attaches the inner Solver, at the first compute()
 void attach_inner( void );

 /// detaches the inner Solver
 void detach_inner( void );

 /// the flag GlobalInformation::str_LocalFixingAllowed, true when absent
 [[nodiscard]] bool local_fixing_allowed( void );

 /// true if operator o applies to x, the extended initial state of the
 /// PlanningBlock
 [[nodiscard]] bool applies( Block::Index o ,
			     const std::vector< Block::Index > & x ) const;

 PlanningBlock * f_pb = nullptr;  ///< the PlanningBlock
 Solver * f_inner = nullptr;      ///< the inner Solver
 std::unique_ptr< BlockSolverConfig > f_bsc;  ///< its BlockSolverConfig

 int f_transp = 0;                ///< intPRSTransp
 std::string f_bscfg;             ///< str_PRS_BSCfg

 double f_g = 0;                  ///< the cost of the prefix
 std::vector< Block::Index > v_prefix;   ///< the prefix
 OFValue f_lb = -Inf< OFValue >();       ///< the bound of the node
 OFValue f_ub = Inf< OFValue >();        ///< the plan of the node, if any
 long f_evals = 0;                ///< the calls of the inner Solver
 bool f_integer = true;           ///< all the costs are integer

 /// the Collection of GlobalInformation::str_LocalFixingAllowed
 std::shared_ptr< Collection< std::atomic< bool > > > f_lfa_cells;

 /// the cell of GlobalInformation::str_LocalFixingAllowed, nullptr if not
 /// found yet
 std::atomic< bool > * f_lfa_cell = nullptr;

 /// the least cost of a prefix reaching each state seen (intPRSTransp)
 std::map< std::vector< Block::Index > , double > m_seen;

 /// whether m_seen is to be emptied [see add_Modification()]
 std::atomic< bool > f_stale = false;

 /// whether apply() is applying a PlanningStepChange
 std::atomic< bool > f_step = false;

/*------------------------ PRIVATE PART OF THE CLASS -----------------------*/
 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( PlanningRelaxationSolver ) )

/** @} end( group( PlanningRelaxationSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningRelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File PlanningRelaxationSolver.h ------------------*/
/*--------------------------------------------------------------------------*/
