/*--------------------------------------------------------------------------*/
/*--------------------- File PlanningSearchSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the class PlanningSearchSolver, with the domain of the
 * searches of PBeFS over the states of the task of a PlanningBlock.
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

#include <atomic>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <mutex>
#include <thread>

#include "BlockSolverConfig.h"
#include "PlanningSearchSolver.h"

#include "PBeFS/astar/AStar.h"
#include "PBeFS/astar/HDAStar.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

namespace pbefs = PBeFS_di_unipi_it;

using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register PlanningSearchSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( PlanningSearchSolver );

/*--------------------------------------------------------------------------*/
/*----------------------------- THE DOMAIN ---------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a state: the value of each variable
using TaskState = std::vector< Index >;

/// the copy of the PlanningBlock of a worker, with its inner Solver
struct Worker {
 std::unique_ptr< PlanningBlock > pb;
 std::unique_ptr< BlockSolverConfig > bsc;
 Solver * solver = nullptr;

 ~Worker() {
  if( bsc && pb )
   bsc->apply( pb.get() );  // the clear()-ed BlockSolverConfig detaches
  }
 };

/// the domain of the searches of PBeFS over the states of the task of a
/// PlanningBlock, whose heuristic is the bound of the inner Solver of a
/// copy of it per worker
class TaskDomain {
 public:

 using state_type = TaskState;
 using cost_type = double;

 TaskDomain( PlanningBlock * pb , const std::string & bscfg , double maxtime )
  : f_pb( pb ) , f_bscfg( bscfg ) , f_maxtime( maxtime ) ,
    f_start( std::chrono::steady_clock::now() ) {
  f_integer = true;
  for( Index o = 0 ; o < pb->get_NOps() ; ++o ) {
   const double c = pb->get_Op( o ).f_cost;
   f_integer = f_integer && ( c == std::floor( c ) );
   }
  }

 [[nodiscard]] TaskState initial_state( void ) const {
  return( f_pb->get_Init() );
  }

 [[nodiscard]] bool is_goal( const TaskState & s ) const {
  return( f_pb->is_goal( s ) );
  }

 /// the bound of the inner Solver from s, infinite_cost() if it finds no
 /// plan
 [[nodiscard]] double heuristic_or_dead( const TaskState & s ) const {
  const std::chrono::duration< double > t =
                               std::chrono::steady_clock::now() - f_start;
  if( t.count() > f_maxtime ) {
   f_stopped = true;
   return( pbefs::infinite_cost< double >() );
   }
  if( f_bscfg.empty() )
   return( 0 );

  auto & w = worker();
  const std::vector< int > x( s.begin() , s.end() );
  w.pb->chg_init( x , Block::Range( 0 , x.size() ) );
  ++f_evaluated;
  const int st = w.solver->compute();
  if( ( st == Solver::kInfeasible ) || ( st == Solver::kUnbounded ) )
   return( pbefs::infinite_cost< double >() );
  if( ( st < Solver::kOK ) || ( st >= Solver::kError ) )
   throw( std::logic_error( "PlanningSearchSolver: the inner Solver has "
			    "returned " + std::to_string( st ) ) );
  double h = w.solver->get_lb();
  if( ! ( h > -Inf< double >() ) )
   h = 0;
  if( f_integer )
   h = std::ceil( h - 1e-6 );
  return( std::max( h , 0.0 ) );
  }

 [[nodiscard]] double heuristic( const TaskState & s ) const {
  const double h = heuristic_or_dead( s );
  return( h == pbefs::infinite_cost< double >() ? 0 : h );
  }

 [[nodiscard]] std::uint64_t hash( const TaskState & s ) const {
  std::uint64_t h = 0x9e3779b97f4a7c15ULL;
  for( auto x : s ) {
   h ^= x + 0x9e3779b97f4a7c15ULL + ( h << 6 ) + ( h >> 2 );
   h *= 0xbf58476d1ce4e5b9ULL;
   }
  return( h ^ ( h >> 31 ) );
  }

 /// the successors of s, without their heuristic
 template< class F >
 void for_each_successor_state( const TaskState & s , F && f ) const {
  for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
   if( f_pb->applicable( o , s ) ) {
    TaskState t = s;
    f_pb->apply_op( o , t );
    f( t , f_pb->get_Op( o ).f_cost );
    }
  }

 /// the successors of s, with their heuristic
 template< class F >
 void for_each_successor( const TaskState & s , double , F && f ) const {
  for_each_successor_state( s , [ & ]( const TaskState & t , double c ) {
   f( t , c , heuristic( t ) );
   } );
  }

 [[nodiscard]] bool stopped( void ) const { return( f_stopped ); }

 [[nodiscard]] std::uint64_t evaluated( void ) const {
  return( f_evaluated );
  }

 private:

 /// the copy and the inner Solver of the calling thread, made at its first
 /// call: the copy has the BlockConfig of the PlanningBlock
 Worker & worker( void ) const {
  std::lock_guard< std::mutex > lock( f_mutex );
  auto & w = m_workers[ std::this_thread::get_id() ];
  if( ! w ) {
   w = std::make_unique< Worker >();
   w->pb.reset( static_cast< PlanningBlock * >( f_pb->get_R3_Block() ) );
   if( auto bc = f_pb->get_BlockConfig() ) {
    std::unique_ptr< BlockConfig > c( bc->clone() );
    c->apply( w->pb.get() );
    }
   w->pb->set_structure();
   w->pb->generate_abstract_variables();
   w->pb->generate_abstract_constraints();
   w->pb->generate_objective();
   auto cfg = Configuration::deserialize( f_bscfg );
   w->bsc.reset( dynamic_cast< BlockSolverConfig * >( cfg ) );
   if( ! w->bsc ) {
    delete cfg;
    throw( std::invalid_argument( "PlanningSearchSolver: " + f_bscfg +
				  " is not a BlockSolverConfig" ) );
    }
   w->bsc->apply( w->pb.get() );
   w->bsc->clear();
   if( w->pb->get_registered_solvers().empty() )
    throw( std::invalid_argument( "PlanningSearchSolver: " + f_bscfg +
				  " attaches no Solver" ) );
   w->solver = w->pb->get_registered_solvers().front();
   }
  return( *w );
  }

 PlanningBlock * f_pb;
 std::string f_bscfg;
 double f_maxtime;
 std::chrono::steady_clock::time_point f_start;
 bool f_integer;
 mutable std::mutex f_mutex;
 mutable std::map< std::thread::id , std::unique_ptr< Worker > > m_workers;
 mutable std::atomic< std::uint64_t > f_evaluated = 0;
 mutable std::atomic< bool > f_stopped = false;
 };

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------- METHODS OF PlanningSearchSolver ----------------------*/
/*--------------------------------------------------------------------------*/

void PlanningSearchSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;
 Solver::set_Block( block );
 f_pb = dynamic_cast< PlanningBlock * >( block );
 if( block && ( ! f_pb ) )
  throw( std::invalid_argument( "PlanningSearchSolver::set_Block: the "
				"Block is not a PlanningBlock" ) );
 v_plan.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 }

/*--------------------------------------------------------------------------*/
/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/
/*--------------------------------------------------------------------------*/

void PlanningSearchSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):   f_maxiter = value; return;
  case( intMaxThread ): f_maxthread = value; return;
  default: Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void PlanningSearchSolver::set_par( idx_type par , double value )
{
 if( par == dblMaxTime ) {
  f_maxtime = value;
  return;
  }
 Solver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void PlanningSearchSolver::set_par( idx_type par , std::string && value )
{
 if( par == str_PSS_BSCfg ) {
  f_bscfg = std::move( value );
  return;
  }
 Solver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::get_dflt_str_par( idx_type par )
 const
{
 static const std::string none;
 if( par == str_PSS_BSCfg )
  return( none );
 return( Solver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int PlanningSearchSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):   return( f_maxiter );
  case( intMaxThread ): return( f_maxthread );
  default: return( Solver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double PlanningSearchSolver::get_dbl_par( idx_type par ) const
{
 if( par == dblMaxTime )
  return( f_maxtime );
 return( Solver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::get_str_par( idx_type par ) const
{
 if( par == str_PSS_BSCfg )
  return( f_bscfg );
 return( Solver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PlanningSearchSolver::str_par_str2idx(
					    const std::string & name ) const
{
 if( name == "str_PSS_BSCfg" )
  return( str_PSS_BSCfg );
 return( Solver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::str_par_idx2str( idx_type idx )
 const
{
 static const std::string name = "str_PSS_BSCfg";
 if( idx == str_PSS_BSCfg )
  return( name );
 return( Solver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int PlanningSearchSolver::compute( bool changedvars )
{
 if( ! f_pb )
  throw( std::logic_error( "PlanningSearchSolver::compute: no "
			   "PlanningBlock" ) );

 v_plan.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 f_expanded = f_evaluated = 0;

 const auto threads =
                  unsigned( ThinComputeInterface::max_thread( f_maxthread ) );
 const TaskDomain d( f_pb , f_bscfg , f_maxtime );
 pbefs::Solution< TaskState , double > sol;
 if( threads > 1 ) {
  pbefs::HDAOptions o;
  o.threads = threads;
  o.node_limit = std::size_t( std::max( f_maxiter , 0 ) );
  const pbefs::StateHashDistribution< TaskDomain > dist( d );
  pbefs::HDAStar< TaskDomain > s( d , dist , o );
  sol = s.solve();
  }
 else {
  pbefs::SearchOptions o;
  o.node_limit = std::size_t( std::max( f_maxiter , 0 ) );
  sol = pbefs::astar( d , pbefs::OpenKind::automatic , o );
  }
 f_expanded = sol.stats.expanded;
 f_evaluated = d.evaluated();

 if( sol.solved() ) {
  // the operators along the path: from each state, an applicable operator
  // leading to the next one, the cheapest if there are several
  for( std::size_t i = 0 ; i + 1 < sol.path.size() ; ++i ) {
   const auto & s = sol.path[ i ];
   Index best = Inf< Index >();
   for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
    if( f_pb->applicable( o , s ) ) {
     TaskState t = s;
     f_pb->apply_op( o , t );
     if( ( t == sol.path[ i + 1 ] ) &&
	 ( ( best == Inf< Index >() ) ||
	   ( f_pb->get_Op( o ).f_cost < f_pb->get_Op( best ).f_cost ) ) )
      best = o;
     }
   if( best == Inf< Index >() )
    throw( std::logic_error( "PlanningSearchSolver::compute: no operator "
			     "between two states of the path" ) );
   v_plan.push_back( best );
   }
  double cost = 0;
  for( auto o : v_plan )
   cost += f_pb->get_Op( o ).f_cost;
  f_lb = f_ub = cost;
  return( kOK );
  }

 if( d.stopped() )
  return( kStopTime );
 if( sol.status == pbefs::Status::node_limit )
  return( kStopIter );
 return( kInfeasible );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void PlanningSearchSolver::get_var_solution( Configuration * )
{
 if( f_pb && has_var_solution() &&
     ( f_pb->get_structure_type() != PlanningBlock::kNoStructure ) )
  f_pb->set_plan_solution( v_plan );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File PlanningSearchSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
