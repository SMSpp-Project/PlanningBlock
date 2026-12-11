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

#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <shared_mutex>
#include <thread>

#include "BlockSolverConfig.h"
#include "CDASolver.h"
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

 // the clear()-ed BlockSolverConfig only detaches the inner Solver, so that
 // nothing is built here even if the Worker is destroyed by an exception
 // thrown before bsc was clear()-ed; a destructor that throws ends the
 // program, and it runs also while an exception of the search (e.g., the
 // memory exhausted) is going up, which then has to reach the caller, hence
 // what the detaching throws is dropped
 ~Worker() {
  if( bsc && pb )
   try {
    bsc->clear();
    bsc->apply( pb.get() );
    }
   catch( ... ) {}
  }
 };

/// the dual solutions of the relaxation kept, shared by the workers: each
/// gives the bound h_P( s ) = c_P - \sum_i \pi_i( s ) in every state s
/// [see the comments of PlanningSearchSolver]
class Potentials {
 public:

 explicit Potentials( int maxpot ) : f_max( std::size_t( std::max( maxpot ,
								  0 ) ) ) {}

 /// the maximum of the bounds of the dual solutions kept in s, 0 if none
 [[nodiscard]] double bound( const TaskState & s ) const {
  std::shared_lock lock( f_mutex );
  double h = 0;
  for( const auto & p : v_pot )
   h = std::max( h , value( p , s ) );
  return( h );
  }

 /// adds the dual solution of the relaxation of pb, of value v, whose
 /// initial state is s, unless intPSSMaxPot are kept; throws if it and
 /// those kept do not bound each other's values
 void add( const PlanningBlock & pb , const TaskState & s , double v ) {
  std::unique_lock lock( f_mutex );
  if( v_pot.size() >= f_max )
   return;
  if( ! f_map )
   f_map = & pb;  // the nodes of the states are the same in every copy
  Pot p;
  p.s = s;
  p.v = v;
  p.c = v;
  p.pi.resize( pb.get_number_flows() );
  try {
   for( Index i = 0 ; i < p.pi.size() ; ++i ) {
    p.pi[ i ].resize( pb.get_state_nodes( i ) );
    for( Index n = 0 ; n < p.pi[ i ].size() ; ++n )
     p.pi[ i ][ n ] = pb.get_flow( i )->get_pi( n );
    p.c += p.pi[ i ][ pb.get_state_node( i , s ) ];
    }
   }
  catch( const std::logic_error & ) {
   throw( std::logic_error( "PlanningSearchSolver: the inner Solver gives "
			    "no potentials of the nodes" ) );
   }
  for( const auto & q : v_pot )
   if( ( value( q , s ) > v + tol( v ) ) || ( value( p , q.s ) > q.v +
					      tol( q.v ) ) )
    throw( std::logic_error( "PlanningSearchSolver: the dual solution of "
			     "the inner Solver does not agree with its "
			     "bound" ) );
  v_pot.push_back( std::move( p ) );
  }

 private:

 /// a dual solution: the constant c_P, the potentials \pi_i of the nodes
 /// of the states, and the state and the value where it was computed
 struct Pot {
  double c;
  std::vector< std::vector< double > > pi;
  TaskState s;
  double v;
  };

 [[nodiscard]] double value( const Pot & p , const TaskState & s ) const {
  double h = p.c;
  for( Index i = 0 ; i < p.pi.size() ; ++i )
   h -= p.pi[ i ][ f_map->get_state_node( i , s ) ];
  return( h );
  }

 static double tol( double v ) { return( 1e-6 * std::max( 1.0 ,
							std::abs( v ) ) ); }

 std::size_t f_max;
 const PlanningBlock * f_map = nullptr;
 std::vector< Pot > v_pot;
 mutable std::shared_mutex f_mutex;
 };

/// the domain of the searches of PBeFS over the states of the task of a
/// PlanningBlock, whose heuristic is the bound of the inner Solver of a
/// copy of it per worker
class TaskDomain {
 public:

 using state_type = TaskState;
 using cost_type = double;

 TaskDomain( PlanningBlock * pb , const std::string & bscfg , double maxtime ,
	     int heur , int maxpot )
  : f_pb( pb ) , f_bscfg( bscfg ) , f_maxtime( maxtime ) , f_heur( heur ) ,
    f_pots( maxpot ) , f_start( std::chrono::steady_clock::now() ) {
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
  if( f_heur == 2 )
   return( cheap_heuristic( s ) );
  if( f_bscfg.empty() )
   return( 0 );
  return( relaxation( s , f_heur == 1 ) );
  }

 /// the maximum of the bounds of the dual solutions kept
 [[nodiscard]] double cheap_heuristic( const TaskState & s ) const {
  return( rounded( f_pots.bound( s ) ) );
  }

 /// with intPSSHeur 2, the dual solutions of the initial state and of n
 /// states at the end of random walks from it, of a length drawn between 1
 /// and twice the bound of the initial state over the mean cost
 void sample( int n ) const {
  if( f_bscfg.empty() )
   return;
  const TaskState s0 = initial_state();
  const double h0 = relaxation( s0 , true );
  if( h0 == pbefs::infinite_cost< double >() )
   return;
  double mean = 0;
  for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
   mean += f_pb->get_Op( o ).f_cost;
  mean = f_pb->get_NOps() ? mean / f_pb->get_NOps() : 1;
  const int len = std::max( 1 , int( std::ceil( 2 * h0 / std::max( mean ,
								 1e-9 ) ) ) );
  std::mt19937 gen( 0 );
  std::vector< Index > ops;
  for( int k = 0 ; k < n ; ++k ) {
   TaskState s = s0;
   const int l = std::uniform_int_distribution< int >( 1 , len )( gen );
   for( int t = 0 ; t < l ; ++t ) {
    ops.clear();
    for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
     if( f_pb->applicable( o , s ) )
      ops.push_back( o );
    if( ops.empty() )
     break;
    f_pb->apply_op( ops[ std::uniform_int_distribution< std::size_t >(
			  0 , ops.size() - 1 )( gen ) ] , s );
    }
   ( void ) relaxation( s , true );
   }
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

 /// the bound of the inner Solver from s, infinite_cost() if it finds no
 /// plan, its dual solution kept if keep
 double relaxation( const TaskState & s , bool keep ) const {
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
  const double lb = w.solver->get_lb();
  if( ! ( lb > -Inf< double >() ) )
   return( 0 );
  if( keep ) {
   auto cda = dynamic_cast< CDASolver * >( w.solver );
   if( ! cda )
    throw( std::invalid_argument( "PlanningSearchSolver: the inner Solver "
				  "gives no dual solution, it is not a "
				  "CDASolver" ) );
   cda->get_dual_solution();
   f_pots.add( *w.pb , s , lb );
   }
  return( rounded( lb ) );
  }

 /// a bound rounded up if the costs are integer, and not negative
 [[nodiscard]] double rounded( double h ) const {
  if( f_integer )
   h = std::ceil( h - 1e-6 );
  return( std::max( h , 0.0 ) );
  }

 /// the copy and the inner Solver of the calling thread, made at its first
 /// call: the copy has the BlockConfig of the PlanningBlock, and it is kept
 /// only once complete, so that a call that throws leaves no half Worker
 Worker & worker( void ) const {
  std::lock_guard< std::mutex > lock( f_mutex );
  auto & slot = m_workers[ std::this_thread::get_id() ];
  if( ! slot ) {
   auto w = std::make_unique< Worker >();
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
   slot = std::move( w );
   }
  return( *slot );
  }

 PlanningBlock * f_pb;
 std::string f_bscfg;
 double f_maxtime;
 int f_heur;
 mutable Potentials f_pots;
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
  case( intPSSHeur ):   f_heur = value; return;
  case( intPSSMaxPot ): f_maxpot = value; return;
  case( intPSSSample ): f_sample = value; return;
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
  case( intPSSHeur ):   return( f_heur );
  case( intPSSMaxPot ): return( f_maxpot );
  case( intPSSSample ): return( f_sample );
  default: return( Solver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int PlanningSearchSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intPSSHeur ):   return( 0 );
  case( intPSSMaxPot ): return( 32 );
  case( intPSSSample ): return( 16 );
  default: return( Solver::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PlanningSearchSolver::int_par_str2idx(
					    const std::string & name ) const
{
 if( name == "intPSSHeur" )
  return( intPSSHeur );
 if( name == "intPSSMaxPot" )
  return( intPSSMaxPot );
 if( name == "intPSSSample" )
  return( intPSSSample );
 return( Solver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::int_par_idx2str( idx_type idx )
 const
{
 static const std::array< std::string , 3 > names = {
  "intPSSHeur" , "intPSSMaxPot" , "intPSSSample" };
 if( ( idx >= intPSSHeur ) && ( idx < intLastAlgParPSS ) )
  return( names[ idx - intPSSHeur ] );
 return( Solver::int_par_idx2str( idx ) );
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
 const TaskDomain d( f_pb , f_bscfg , f_maxtime , f_heur , f_maxpot );
 if( f_heur == 2 )
  d.sample( f_sample );
 pbefs::Solution< TaskState , double > sol;
 if( threads > 1 ) {
  pbefs::HDAOptions o;
  o.threads = threads;
  o.lazy_heuristic = ( f_heur == 1 );
  o.node_limit = std::size_t( std::max( f_maxiter , 0 ) );
  const pbefs::StateHashDistribution< TaskDomain > dist( d );
  pbefs::HDAStar< TaskDomain > s( d , dist , o );
  sol = s.solve();
  }
 else {
  pbefs::SearchOptions o;
  o.node_limit = std::size_t( std::max( f_maxiter , 0 ) );
  o.lazy_heuristic = ( f_heur == 1 );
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
