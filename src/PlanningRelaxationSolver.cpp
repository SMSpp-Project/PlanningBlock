/*--------------------------------------------------------------------------*/
/*-------------------- File PlanningRelaxationSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the classes PlanningStepChange and
 * PlanningRelaxationSolver.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <cmath>

#include "PlanningRelaxationSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register PlanningStepChange in the Change factory

SMSpp_insert_in_factory_cpp_1( PlanningStepChange );

// register PlanningRelaxationSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( PlanningRelaxationSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS OF PlanningStepChange ----------------------*/
/*--------------------------------------------------------------------------*/

Change * PlanningStepChange::apply( Block * block , bool doUndo ,
				    ModParam issueMod , ModParam issueAMod )
{
 // a finite budget of the operator goes down by one forward, up backward
 auto pb = dynamic_cast< PlanningBlock * >( block );
 const double b = pb ? pb->get_operator_budget( f_op ) : Inf< double >();
 if( f_forward && ( b <= 0 ) )
  throw( std::logic_error( "PlanningStepChange::apply: operator " +
			   std::to_string( f_op ) + " has no budget left" ) );

 // the undo of the initial state is kept anyway, to restore it if the
 // change of the budget throws
 auto undo = PlanningBlockChange::apply( block , true , issueMod ,
					 issueAMod );
 if( b < Inf< double >() )
  try {
   pb->chg_operator_budgets( std::vector< double >{ f_forward ? b - 1
						           : b + 1 } ,
			     Block::Range( f_op , f_op + 1 ) , issueMod ,
			     issueAMod );
   }
  catch( ... ) {
   if( undo ) {
    delete undo->apply( block , false , issueMod , issueAMod );
    delete undo;
    }
   throw;
   }

 if( ( ! undo ) || ( ! doUndo ) ) {
  delete undo;
  return( nullptr );
  }

 // the undo of the PlanningBlockChange, with the operator and the other
 // direction
 auto pbc = static_cast< PlanningBlockChange * >( undo );
 auto step = new PlanningStepChange( f_op , ! f_forward ,
				     Block::Subset( pbc->nms() ) ,
				     std::vector< double >( pbc->values() ) );
 delete undo;
 return( step );
 }

/*--------------------------------------------------------------------------*/

void PlanningStepChange::deserialize( const netCDF::NcGroup & group )
{
 PlanningBlockChange::deserialize( group );
 auto op = group.getAtt( "Operator" );
 if( op.isNull() )
  throw( std::invalid_argument( "PlanningStepChange::deserialize: no "
				"Operator" ) );
 unsigned int o;
 op.getValues( & o );
 f_op = o;
 int fw = 1;
 if( auto a = group.getAtt( "Forward" ) ; ! a.isNull() )
  a.getValues( & fw );
 f_forward = bool( fw );
 }

/*--------------------------------------------------------------------------*/

void PlanningStepChange::serialize( netCDF::NcGroup & group ) const
{
 PlanningBlockChange::serialize( group );
 group.putAtt( "Operator" , netCDF::NcUint() , ( unsigned int ) f_op );
 group.putAtt( "Forward" , netCDF::NcInt() , f_forward ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF PlanningRelaxationSolver -------------------*/
/*--------------------------------------------------------------------------*/

PlanningRelaxationSolver::~PlanningRelaxationSolver()
{
 detach_inner();
 }

/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 detach_inner();
 Solver::set_Block( block );
 f_pb = dynamic_cast< PlanningBlock * >( block );
 if( block && ( ! f_pb ) )
  throw( std::invalid_argument( "PlanningRelaxationSolver::set_Block: the "
				"Block is not a PlanningBlock" ) );
 f_g = 0;
 v_prefix.clear();
 m_seen.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 f_integer = true;
 if( f_pb )
  for( Index o = 0 ; o < f_pb->get_NOps() ; ++o ) {
   const double c = f_pb->get_Op( o ).f_cost;
   f_integer = f_integer && ( c == std::floor( c ) );
   }
 }

/*--------------------------------------------------------------------------*/
/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/
/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::set_par( idx_type par , int value )
{
 if( par == intPRSTransp ) {
  f_transp = value;
  if( ! f_transp )
   m_seen.clear();
  return;
  }
 Solver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::set_par( idx_type par , std::string && value )
{
 if( par == str_PRS_BSCfg ) {
  if( value != f_bscfg )
   detach_inner();
  f_bscfg = std::move( value );
  return;
  }
 Solver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

int PlanningRelaxationSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intPRSTransp )
  return( 0 );
 return( Solver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningRelaxationSolver::get_dflt_str_par( idx_type par )
 const
{
 static const std::string none;
 if( par == str_PRS_BSCfg )
  return( none );
 return( Solver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int PlanningRelaxationSolver::get_int_par( idx_type par ) const
{
 if( par == intPRSTransp )
  return( f_transp );
 return( Solver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningRelaxationSolver::get_str_par( idx_type par )
 const
{
 if( par == str_PRS_BSCfg )
  return( f_bscfg );
 return( Solver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PlanningRelaxationSolver::int_par_str2idx(
					    const std::string & name ) const
{
 if( name == "intPRSTransp" )
  return( intPRSTransp );
 return( Solver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningRelaxationSolver::int_par_idx2str( idx_type idx )
 const
{
 static const std::string name = "intPRSTransp";
 if( idx == intPRSTransp )
  return( name );
 return( Solver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PlanningRelaxationSolver::str_par_str2idx(
					    const std::string & name ) const
{
 if( name == "str_PRS_BSCfg" )
  return( str_PRS_BSCfg );
 return( Solver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningRelaxationSolver::str_par_idx2str( idx_type idx )
 const
{
 static const std::string name = "str_PRS_BSCfg";
 if( idx == str_PRS_BSCfg )
  return( name );
 return( Solver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// whether mod, or one inside it, changes the goal, the costs, the
/// operators available or, unless step, the budgets of a PlanningBlock
bool changes_task( const Modification & mod , bool step )
{
 if( auto g = dynamic_cast< const GroupModification * >( & mod ) ) {
  for( const auto & m : g->sub_Modifications() )
   if( m && changes_task( *m , step ) )
    return( true );
  return( false );
  }
 if( auto p = dynamic_cast< const PlanningBlockMod * >( & mod ) )
  return( ( p->type() != PlanningBlockMod::eChgInit ) &&
	  ( ( ! step ) || ( p->type() != PlanningBlockMod::eChgBudget ) ) );
 return( false );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::add_Modification( sp_Mod & mod )
{
 if( mod && changes_task( *mod , f_step.load() ) )
  f_stale.store( true );
 }

/*--------------------------------------------------------------------------*/

int PlanningRelaxationSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 static const std::string _prfx = "PlanningRelaxationSolver::compute: ";

 if( ! f_pb )
  throw( std::logic_error( _prfx + "no PlanningBlock" ) );

 // the PlanningBlock is read_lock()-ed, unless the identity of this Solver
 // owns it already, as long as it is read here: it is given back before the
 // inner Solver, which is registered to it and locks it itself, is attached
 // and run, and however this method is left. One that cannot be locked is
 // reported by the return value
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( kBlockLocked );

 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 const auto & s = f_pb->get_Init();

 // a prefix reaching a state seen with a cheaper one is no better, if
 // the costs, the goal and the operators have not changed since; the node
 // is only dominated, not empty, and it is not pruned when the tree is
 // retained across changes of the data
 if( f_stale.exchange( false ) )
  m_seen.clear();
 if( f_transp && local_fixing_allowed() ) {
  // the state, and the finite budgets left
  auto key = s;
  for( auto b : f_pb->get_operator_budgets() )
   if( b < Inf< double >() )
    key.push_back( Index( b ) );
  auto [ it , fresh ] = m_seen.try_emplace( std::move( key ) , f_g );
  if( ! fresh ) {
   if( it->second < f_g ) {
    f_lb = Inf< OFValue >();
    return( kInfeasible );
    }
   it->second = f_g;
   }
  }

 // the prefix is a plan: the costs being nonnegative, the node is solved
 auto x = s;
 f_pb->evaluate_axioms( x );
 if( f_pb->is_goal( x ) ) {
  f_lb = f_ub = f_g;
  return( kOK );
  }

 // no operator applies: no plan goes on from here
 bool any = false;
 for( Index o = 0 ; ( o < f_pb->get_NOps() ) && ( ! any ) ; ++o )
  any = applies( o , x );
 if( ! any ) {
  f_lb = Inf< OFValue >();
  return( kInfeasible );
  }

 // with no inner Solver, the cost of the prefix alone
 if( f_bscfg.empty() ) {
  f_lb = f_g;
  return( kOK );
  }

 // the bound of the inner Solver from the state
 lck.unlock();
 attach_inner();
 ++f_evals;
 const int st = f_inner->compute( changedvars );
 if( ( st == kInfeasible ) || ( st == kUnbounded ) ) {
  f_lb = Inf< OFValue >();
  return( kInfeasible );
  }
 if( ( st < kOK ) || ( st >= kError ) )
  return( st );
 double h = f_inner->get_lb();
 if( ! ( h > -Inf< OFValue >() ) )
  h = 0;
 if( f_integer )
  h = std::ceil( h - 1e-6 );
 f_lb = f_g + std::max( h , 0.0 );
 return( kOK );
 }

/*--------------------------------------------------------------------------*/

bool PlanningRelaxationSolver::local_fixing_allowed( void )
{
 if( ( ! f_lfa_cell ) && f_global_information ) {
  auto cells = f_global_information->get_from_Universe<
                std::atomic< bool > >( GlobalInformation::str_AtomicFlags );
  if( cells && cells->contains( GlobalInformation::str_LocalFixingAllowed ) ) {
   f_lfa_cell = &( ( *cells )[ GlobalInformation::str_LocalFixingAllowed ] );
   f_lfa_cells = std::move( cells );
   }
  }

 return( f_lfa_cell ? f_lfa_cell->load() : true );

 }  // end( PlanningRelaxationSolver::local_fixing_allowed )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::get_var_solution( Configuration * )
{
 // the Variable of the PlanningBlock are those of the bound, over the
 // state of the node and not over that of the task: the plan is prefix()
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF THE RelaxationSolver ---------------------*/
/*--------------------------------------------------------------------------*/

Change * PlanningRelaxationSolver::apply( Change * chg , bool doUndo )
{
 // the budgets that a step changes leave the table of the states valid
 auto step = dynamic_cast< PlanningStepChange * >( chg );
 f_step.store( step != nullptr );
 Change * undo = nullptr;
 try {
  undo = chg->apply( f_Block , doUndo );
  }
 catch( ... ) {
  f_step.store( false );
  throw;
  }
 f_step.store( false );

 // a step moves the prefix and its cost along with the initial state
 if( step ) {
  const double c = f_pb->get_Op( step->op() ).f_cost;
  if( step->forward() ) {
   v_prefix.push_back( step->op() );
   f_g += c;
   }
  else {
   if( v_prefix.empty() || ( v_prefix.back() != step->op() ) )
    throw( std::logic_error( "PlanningRelaxationSolver::apply: the undo of "
			     "an operator not at the end of the prefix" ) );
   v_prefix.pop_back();
   f_g -= c;
   }
  }

 return( undo );
 }

/*--------------------------------------------------------------------------*/

std::vector< Change * > PlanningRelaxationSolver::branch( void )
{
 std::vector< Change * > children;
 auto s = f_pb->get_Init();
 f_pb->evaluate_axioms( s );
 std::vector< Index > t;
 for( Index o = 0 ; o < f_pb->get_NOps() ; ++o ) {
  if( ! applies( o , s ) )
   continue;
  // the primary variables whose value o changes, its conditional effects
  // included, the derived ones following them
  t = s;
  f_pb->apply_op( o , t );
  Block::Subset nms;
  std::vector< double > val;
  for( Index v = 0 ; v < t.size() ; ++v )
   if( ( t[ v ] != s[ v ] ) && ( ! f_pb->is_derived( v ) ) ) {
    nms.push_back( v );
    val.push_back( double( t[ v ] ) );
    }
  children.push_back( new PlanningStepChange( o , true , std::move( nms ) ,
					      std::move( val ) ) );
  }
 return( children );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- PROTECTED METHODS --------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::attach_inner( void )
{
 if( f_inner )
  return;
 if( f_bscfg.empty() )
  throw( std::logic_error( "PlanningRelaxationSolver: no str_PRS_BSCfg" ) );

 auto c = Configuration::deserialize( f_bscfg );
 f_bsc.reset( dynamic_cast< BlockSolverConfig * >( c ) );
 if( ! f_bsc ) {
  delete c;
  throw( std::invalid_argument( "PlanningRelaxationSolver: " + f_bscfg +
				" is not a BlockSolverConfig" ) );
  }

 // the inner Solver is the one that the BlockSolverConfig adds
 const auto before = f_pb->get_registered_solvers();
 f_bsc->apply( f_pb );
 for( auto slv : f_pb->get_registered_solvers() )
  if( std::find( before.begin() , before.end() , slv ) == before.end() ) {
   f_inner = slv;
   break;
   }
 if( ! f_inner )
  throw( std::invalid_argument( "PlanningRelaxationSolver: " + f_bscfg +
				" adds no Solver" ) );
 f_bsc->clear();
 }

/*--------------------------------------------------------------------------*/

void PlanningRelaxationSolver::detach_inner( void )
{
 if( f_bsc && f_pb )
  f_bsc->apply( f_pb );  // the clear()-ed BlockSolverConfig detaches
 f_bsc.reset();
 f_inner = nullptr;
 }

/*--------------------------------------------------------------------------*/

bool PlanningRelaxationSolver::applies( Index o ,
					const std::vector< Index > & x ) const
{
 return( f_pb->applicable( o , x ) &&
	 ( f_pb->get_operator_budget( o ) > 0 ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File PlanningRelaxationSolver.cpp ----------------*/
/*--------------------------------------------------------------------------*/
