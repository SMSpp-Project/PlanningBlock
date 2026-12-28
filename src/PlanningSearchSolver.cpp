/*--------------------------------------------------------------------------*/
/*--------------------- File PlanningSearchSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the class PlanningSearchSolver, with the domain of the
 * A* and HDA* searches over the packed states of the PlanningSASTask of a
 * PlanningBlock and the saturated cost partitionings over its abstractions.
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
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <random>
#include <shared_mutex>
#include <span>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "BlockSolverConfig.h"
#include "CDASolver.h"
#include "PlanningSASTask.h"
#include "PlanningSearchSolver.h"

#include "PBeFS/astar/AStar.h"
#include "PBeFS/astar/CartesianAbstraction.h"
#include "PBeFS/astar/CostPartitioning.h"
#include "PBeFS/astar/DeadEndStore.h"
#include "PBeFS/astar/HDAStar.h"
#include "PBeFS/astar/PortfolioSearch.h"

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

/// a word of a packed state
using Word = PlanningSASTask::Word;

/// the largest cost of an operator with which the searches have integer
/// costs, of 64 bits, if all of them are integer: a node of a search is at
/// the end of a path of the tree of its stored nodes, fewer than 2^44 in
/// any memory, so that its g is below 2^62
constexpr double kMaxIntOpCost = double( 1 << 18 );

/// the largest cost of an operator with which the OPEN list of the
/// searches with integer costs is the bucket queue, whose memory grows with
/// the values of f and g, the heap otherwise
constexpr double kMaxBucketOpCost = double( 1 << 10 );

/// the largest finite heuristic value with integer costs
constexpr std::int64_t kMaxIntCost = std::int64_t( 1 ) << 61;

/// a dual solution of the relaxation: the constant c_P, the potentials
/// \pi_i of the nodes of the states, factor by factor in one array [see
/// Potentials], the state and the value where it was computed, and whether
/// the potentials are its tables [see Potentials::reweight()]
struct Pot {
 double c = 0;
 std::vector< double > pi;
 TaskState s;
 double v = 0;
 bool t = false;
 };

/// the key of the right-hand sides of the relaxation in a state [see
/// intPSSLPMemo], and its hash
using MemoKey = std::vector< std::uint32_t >;

struct MemoKeyHash {
 std::size_t operator()( const MemoKey & k ) const noexcept {
  std::uint64_t h = 1469598103934665603ULL;
  for( auto x : k )
   h = ( h ^ x ) * 1099511628211ULL;
  return( std::size_t( h ^ ( h >> 29 ) ) );
  }
 };

/// the copy of the PlanningBlock of a worker, with its inner Solver, the
/// initial state given to it, the last dual solution read from it and the
/// memo of its values
struct Worker {
 std::unique_ptr< PlanningBlock > pb;
 std::unique_ptr< BlockSolverConfig > bsc;
 Solver * solver = nullptr;
 std::vector< int > x;   ///< the state given to chg_init()
 Pot last;               ///< the last dual solution read
 bool has_last = false;  ///< whether last is one, with intPSSLastPot
 std::unordered_map< MemoKey , double , MemoKeyHash > memo;  ///< the values
 MemoKey key;            ///< the key of the last look-up of memo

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
/// [see the comments of PlanningSearchSolver]; the potentials of all the
/// dual solutions are in one array, a dual solution after the other and in
/// each of them the nodes of a factor after those of the previous one, and
/// the node of each factor in a state is found once for all of them
class Potentials {
 public:

 explicit Potentials( int maxpot ) : f_max( std::size_t( std::max( maxpot ,
								  0 ) ) ) {}

 /// whether add() checks that the dual solutions bound each other's
 /// values, which holds only if all of them are of the same relaxation
 void set_check( bool check ) { f_check = check; }

 /// whether a dual solution added now would be kept
 [[nodiscard]] bool open( void ) const {
  return( f_size.load( std::memory_order_acquire ) < f_max );
  }

 /// the maximum of the bounds in s of the dual solutions kept and of
 /// last, if not nullptr, 0 if none
 [[nodiscard]] double bound( const TaskState & s , const Pot * last ) const {
  if( ! f_ready.load( std::memory_order_acquire ) )
   return( 0 );
  thread_local std::vector< Index > idx;
  places( s , idx );
  double h = last ? value( last->c , last->pi.data() , idx ) : 0;
  std::shared_lock lock( f_mutex );
  for( std::size_t k = 0 ; k < v_c.size() ; ++k )
   h = std::max( h , value( v_c[ k ] , v_pi.data() + k * f_n , idx ) );
  return( h );
  }

 /// writes into p the dual solution of the relaxation of pb, of value v,
 /// whose initial state is s, p not being its tables; the landmark rows,
 /// whose left-hand side depends on the state, enter c_P at their least,
 /// 0, and the transport rows, whose right-hand side does, at their
 /// greatest, 1
 void read( const PlanningBlock & pb , const TaskState & s , double v ,
	    Pot & p ) const {
  std::call_once( f_once , [ & ]( void ) {
   f_map = & pb;  // the nodes of the states are the same in every copy
   v_off.assign( pb.get_number_flows() + 1 , 0 );
   for( Index i = 0 ; i < pb.get_number_flows() ; ++i )
    v_off[ i + 1 ] = v_off[ i ] + pb.get_state_nodes( i );
   f_n = v_off.back();
   f_ready.store( true , std::memory_order_release );
   } );
  p.s = s;
  p.v = v;
  p.t = false;
  p.c = v;
  p.pi.resize( f_n );
  try {
   for( Index i = 0 ; i + 1 < v_off.size() ; ++i ) {
    for( Index n = v_off[ i ] ; n < v_off[ i + 1 ] ; ++n )
     p.pi[ n ] = pb.get_flow( i )->get_pi( n - v_off[ i ] );
    p.c += p.pi[ v_off[ i ] + pb.get_state_node( i , s ) ];
    }
   }
  catch( const std::logic_error & ) {
   throw( std::logic_error( "PlanningSearchSolver: the inner Solver gives "
			    "no potentials of the nodes" ) );
   }
  for( const auto & r : pb.get_landmark_rows() ) {
   const double l = r.get_lhs();
   if( ( l > 0 ) && ( l < Inf< double >() ) )
    p.c -= std::abs( r.get_dual() ) * l;
   }
  for( const auto & r : pb.get_transport_rows() ) {
   const double u = r.get_rhs();
   if( u < 1 )
    p.c -= std::abs( r.get_dual() ) * ( 1 - u );
   }
  // so do the visit rows whose right-hand side depends on the state
  const auto & vr = pb.get_visit_rows();
  for( Index k = 0 ; k < vr.size() ; ++k )
   if( pb.get_visit_row_fact( k ).first < Inf< Index >() ) {
    const double u = vr[ k ].get_rhs();
    if( u < 1 )
     p.c -= std::abs( vr[ k ].get_dual() ) * ( 1 - u );
    }
  }

 /// the potentials of p, read from pb, less the distances of their nodes
 /// to the sinks [see PlanningBlock::get_dual_distances()], c_P being the
 /// same: h_P becomes h_T, and a node from which no sink is reached gets
 /// -infinity, i.e., h = +infinity, a dead end; p, read from pb by read(),
 /// is left as it is with the structures other than kStatic and kGroups,
 /// and, counted by refused(), if get_dual_distances() refuses its reduced
 /// costs or if h_T in its own state is more than its value, which a dual
 /// solution of that value cannot give; true if p has become its tables
 bool reweight( const PlanningBlock & pb , Pot & p ) const {
  if( ( pb.get_structure_type() != PlanningBlock::kStatic ) &&
      ( pb.get_structure_type() != PlanningBlock::kGroups ) )
   return( false );
  thread_local std::vector< double > d , pi;
  pi = p.pi;
  try {
   for( Index i = 0 ; i + 1 < v_off.size() ; ++i ) {
    pb.get_dual_distances( i , d );
    for( Index n = v_off[ i ] ; n < v_off[ i + 1 ] ; ++n )
     pi[ n ] = d[ n - v_off[ i ] ] < Inf< double >() ?
               pi[ n ] - d[ n - v_off[ i ] ] : - Inf< double >();
    }
   }
  catch( const PlanningBlock::NegativeReducedCost & ) {
   f_refused.fetch_add( 1 , std::memory_order_relaxed );
   return( false );
   }
  thread_local std::vector< Index > idx;
  places( p.s , idx );
  if( value( p.c , pi.data() , idx ) > p.v + tol( p.v ) ) {
   f_refused.fetch_add( 1 , std::memory_order_relaxed );
   return( false );
   }
  p.pi.swap( pi );
  p.t = true;
  return( true );
  }

 /// keeps p, unless intPSSMaxPot are kept, and returns whether it is kept;
 /// throws if it and those kept do not bound each other's values, unless
 /// the one that exceeds the value of the other is a table, which can
 /// exceed a value of the inner Solver below that of its relaxation (e.g.,
 /// an inexact one), and then p is not kept, counted by refused() if it is
 /// a table
 bool add( const Pot & p ) {
  std::unique_lock lock( f_mutex );
  if( v_c.size() >= f_max )
   return( false );
  std::vector< Index > is , ip;
  places( p.s , is );
  for( std::size_t k = 0 ; f_check && ( k < v_c.size() ) ; ++k ) {
   places( v_s[ k ] , ip );
   const bool old = value( v_c[ k ] , v_pi.data() + k * f_n , is ) >
                    p.v + tol( p.v );
   const bool now = value( p.c , p.pi.data() , ip ) >
                    v_v[ k ] + tol( v_v[ k ] );
   if( ( old && ! v_t[ k ] ) || ( now && ! p.t ) )
    throw( std::logic_error( "PlanningSearchSolver: the dual solution of "
			     "the inner Solver does not agree with its "
			     "bound" ) );
   if( old || now ) {
    if( p.t )
     f_refused.fetch_add( 1 , std::memory_order_relaxed );
    return( false );
    }
   }
  v_pi.insert( v_pi.end() , p.pi.begin() , p.pi.end() );
  v_c.push_back( p.c );
  v_s.push_back( p.s );
  v_v.push_back( p.v );
  v_t.push_back( p.t );
  f_size.store( v_c.size() , std::memory_order_release );
  return( true );
  }

 /// the tables refused by reweight() and add()
 [[nodiscard]] std::uint64_t refused( void ) const { return( f_refused ); }

 private:

 /// the place in a dual solution of the node of each factor in s
 void places( const TaskState & s , std::vector< Index > & idx ) const {
  idx.resize( v_off.size() - 1 );
  for( Index i = 0 ; i < idx.size() ; ++i )
   idx[ i ] = v_off[ i ] + f_map->get_state_node( i , s );
  }

 /// c_P - \sum_i \pi_i at the places idx of the potentials pi
 static double value( double c , const double * pi ,
		      const std::vector< Index > & idx ) {
  double h = c;
  for( auto n : idx )
   h -= pi[ n ];
  return( h );
  }

 static double tol( double v ) { return( 1e-6 * std::max( 1.0 ,
							std::abs( v ) ) ); }

 std::size_t f_max;
 bool f_check = true;                     ///< see set_check()
 std::atomic< std::size_t > f_size = 0;   ///< the dual solutions kept
 mutable std::once_flag f_once;           ///< sets the layout
 mutable std::atomic< bool > f_ready = false;
 mutable const PlanningBlock * f_map = nullptr;
 mutable std::vector< Index > v_off;      ///< the first node of each factor
 mutable Index f_n = 0;                   ///< the nodes of all of them
 std::vector< double > v_pi;              ///< the potentials, as above
 std::vector< double > v_c;               ///< c_P of each
 std::vector< TaskState > v_s;            ///< the state of each
 std::vector< double > v_v;               ///< the value of each
 std::vector< bool > v_t;                 ///< whether each is a table
 mutable std::atomic< std::uint64_t > f_refused = 0;  ///< see refused()
 mutable std::shared_mutex f_mutex;
 };

/*--------------------------------------------------------------------------*/

/// the PlanningSASTask as a factored domain over the unpacked states, the
/// cost of an operator being its cost in the task in units of 2^-k, rounded
/// down; with axioms, its variables are the primary ones of the task,
/// renumbered in their order, and the derived facts are left out of the
/// preconditions and of the goal [see PlanningSASTask], a relaxation of
/// the task, the conditions of the conditional effects having none
class SASFactoredView {
 public:

 using state_type = TaskState;
 using cost_type = std::int64_t;

 /// the variable of no index, a derived one
 static constexpr std::uint32_t kNoVar = 0xFFFFFFFF;

 SASFactoredView( const PlanningSASTask & task , unsigned k )
  : f_task( task ) , v_cost( task.num_operators() ) {
  for( std::uint32_t o = 0 ; o < v_cost.size() ; ++o )
   v_cost[ o ] = pbefs::scaled_cost( task.operator_cost( o ) , k );
  std::vector< Word > w( std::max< std::size_t >( task.words() , 1 ) );
  task.initial_state( w.data() );
  task.unpack( w.data() , v_init );
  if( ! task.has_axioms() )
   return;
  v_pos.assign( task.num_variables() , kNoVar );
  for( std::uint32_t v = 0 ; v < task.num_variables() ; ++v )
   if( ! task.is_derived( v ) ) {
    v_pos[ v ] = std::uint32_t( v_var.size() );
    v_var.push_back( v );
    }
  }

 [[nodiscard]] std::size_t num_variables( void ) const {
  return( v_pos.empty() ? f_task.num_variables() : v_var.size() );
  }

 /// the variable of the task of the variable v of the view
 [[nodiscard]] std::uint32_t task_var( std::uint32_t v ) const {
  return( v_pos.empty() ? v : v_var[ v ] );
  }

 /// the variable of the view of the variable v of the task, kNoVar if v is
 /// derived
 [[nodiscard]] std::uint32_t view_var( std::uint32_t v ) const {
  return( v_pos.empty() ? v : v_pos[ v ] );
  }

 [[nodiscard]] std::size_t range( std::uint32_t v ) const {
  return( f_task.range( task_var( v ) ) );
  }

 [[nodiscard]] TaskState initial_state( void ) const { return( v_init ); }

 [[nodiscard]] std::uint32_t value( const TaskState & s , std::uint32_t v )
  const { return( std::uint32_t( s[ task_var( v ) ] ) ); }

 void values( const TaskState & s , std::span< std::uint32_t > x ) const {
  if( v_pos.empty() )
   for( std::size_t v = 0 ; v < x.size() ; ++v )
    x[ v ] = std::uint32_t( s[ v ] );
  else
   for( std::size_t v = 0 ; v < x.size() ; ++v )
    x[ v ] = std::uint32_t( s[ v_var[ v ] ] );
  }

 [[nodiscard]] std::size_t num_operators( void ) const {
  return( v_cost.size() );
  }

 [[nodiscard]] cost_type operator_cost( std::uint32_t o ) const {
  return( v_cost[ o ] );
  }

 template< class F >
 void for_each_precondition( std::uint32_t o , F && f ) const {
  if( v_pos.empty() )
   f_task.for_each_precondition( o , f );
  else
   f_task.for_each_precondition( o , [ & ]( std::uint32_t v ,
					    std::uint32_t d ) {
    f( v_pos[ v ] , d );
    } );
  }

 template< class F >
 void for_each_effect( std::uint32_t o , F && f ) const {
  if( v_pos.empty() )
   f_task.for_each_effect( o , f );
  else
   f_task.for_each_effect( o , [ & ]( std::uint32_t v , std::uint32_t d ) {
    f( v_pos[ v ] , d );
    } );
  }

 template< class F >
 void for_each_goal_fact( F && f ) const {
  if( v_pos.empty() )
   f_task.for_each_goal_fact( f );
  else
   f_task.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t d ) {
    f( v_pos[ v ] , d );
    } );
  }

 [[nodiscard]] std::string_view operator_name( std::uint32_t o ) const {
  return( f_task.operator_name( o ) );
  }

 [[nodiscard]] bool has_conditional_effects( void ) const {
  return( f_task.has_conditional_effects() );
  }

 /// the conditional effects of o, their conditions as FactoredFact
 template< class F >
 void for_each_conditional_effect( std::uint32_t o , F && f ) const {
  using Fact = PlanningSASTask::Fact;
  std::vector< pbefs::FactoredFact > c;
  f_task.for_each_conditional_effect( o , [ & ]( std::uint32_t v ,
						 std::uint32_t d ,
						 std::span< const Fact > cf ) {
   c.clear();
   for( const auto & x : cf )
    c.push_back( { view_var( x.var ) , x.value } );
   f( view_var( v ) , d , std::span< const pbefs::FactoredFact >( c ) );
   } );
  }

 private:

 const PlanningSASTask & f_task;
 std::vector< cost_type > v_cost;
 TaskState v_init;
 std::vector< std::uint32_t > v_var;  ///< with axioms, the primary ones
 std::vector< std::uint32_t > v_pos;  ///< and the place of each in them
 };

static_assert( pbefs::BulkFactoredDomain< SASFactoredView > );
static_assert( pbefs::NamedFactoredDomain< SASFactoredView > );
static_assert( pbefs::ConditionalFactoredDomain< SASFactoredView > );

/*--------------------------------------------------------------------------*/

/// the largest real cost of an operator in the saturated cost
/// partitioning, in its units of 2^-k
constexpr double kMaxSCPOpCost = double( 1 << 20 );

/// the most abstract states of a projection, and of all of them
constexpr std::uint64_t kMaxSCPStates = std::uint64_t( 1 ) << 20;
constexpr std::uint64_t kMaxSCPTotal = std::uint64_t( 1 ) << 24;

/// the states sampled to choose the orders of the cost partitioning
constexpr std::size_t kSCPSamples = 1000;

/// the subtasks of the Cartesian abstractions of a task, with the gates of
/// those of the landmarks [see subtasks()]
struct CartesianSubtasks {
 std::vector< pbefs::CartesianSubtask > tasks;  ///< the subtasks
 /// by subtask, the facts possibly before its landmark, empty for a fact
 /// of the goal: the entry d of the row v is 1 if v = d is one of them
 std::vector< std::vector< std::vector< char > > > before;
 };

/// the subtasks of the Cartesian abstractions of the landmark subtasks of
/// task (Seipp and Helmert, JAIR 2018) over the view d, the facts of the
/// derived variables left out: the goal of one fact each, the fact
/// landmarks of task not true in its initial state and the facts of its
/// goal, by decreasing layer of the relaxed exploration (the unreached
/// facts first) and then by variable and value; the initial states are the
/// initial state of task, or with pbinit, for a landmark l not true in it,
/// the Cartesian set of the facts possibly before l [see
/// PlanningFactLandmarks::possibly_before()]; the facts possibly before
/// each landmark that is not a fact of the goal are given as well, since
/// its abstraction counts only on the states made of them [see
/// SCPHeuristic]
CartesianSubtasks subtasks( const PlanningSASTask & task ,
			     const SASFactoredView & d , bool pbinit )
{
 using Fact = PlanningSASTask::Fact;
 const PlanningFactLandmarks lm( task );
 std::vector< Fact > f , goal;
 for( std::size_t i = 0 ; i < lm.landmarks().size() ; ++i )
  if( ( ! lm.initially_true( i ) ) &&
      ( ! task.is_derived( lm.landmarks()[ i ].var ) ) )
   f.push_back( lm.landmarks()[ i ] );
 task.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t d ) {
  f.push_back( { v , d } );
  goal.push_back( { v , d } );
  } );
 const auto less = []( const Fact & a , const Fact & b ) {
  return( ( a.var < b.var ) || ( ( a.var == b.var ) &&
				 ( a.value < b.value ) ) );
  };
 const auto same = []( const Fact & a , const Fact & b ) {
  return( ( a.var == b.var ) && ( a.value == b.value ) );
  };
 std::sort( f.begin() , f.end() , [ & ]( const Fact & a , const Fact & b ) {
  const auto la = lm.layer( a ) , lb = lm.layer( b );
  if( la != lb )
   return( la > lb );
  return( less( a , b ) );
  } );
 f.erase( std::unique( f.begin() , f.end() , same ) , f.end() );
 std::sort( goal.begin() , goal.end() , less );
 CartesianSubtasks g;
 g.tasks.resize( f.size() );
 g.before.resize( f.size() );
 for( std::size_t i = 0 ; i < f.size() ; ++i ) {
  const pbefs::FactoredFact ff{ d.view_var( f[ i ].var ) , f[ i ].value };
  g.tasks[ i ].goal = pbefs::CartesianGoal::of_facts(
		       d.num_variables() ,
		       std::span< const pbefs::FactoredFact >( & ff , 1 ) );
  const auto l = lm.layer( f[ i ] );
  if( ( ! lm.solvable() ) || ( l == 0 ) ||
      ( l == PlanningFactLandmarks::kUnreached ) )
   continue;                         // from the initial state of task
  auto pb = lm.possibly_before( task , f[ i ] );
  if( pbinit ) {
   g.tasks[ i ].init = pbefs::CartesianSet::any( d.num_variables() );
   for( std::uint32_t k = 0 ; k < d.num_variables() ; ++k ) {
    const auto & r = pb[ d.task_var( k ) ];
    if( std::find( r.begin() , r.end() , 0 ) != r.end() )
     for( std::uint32_t x = 0 ; x < r.size() ; ++x )
      if( r[ x ] )
       g.tasks[ i ].init.values[ k ].push_back( x );
    }
   }
  if( ! std::binary_search( goal.begin() , goal.end() , f[ i ] , less ) ) {
   for( std::uint32_t v = 0 ; v < pb.size() ; ++v )
    if( task.is_derived( v ) )       // the gate reads the primary ones
     std::fill( pb[ v ].begin() , pb[ v ].end() , char( 1 ) );
   g.before[ i ] = std::move( pb );
   }
  }
 return( g );
 }

/// the saturated cost partitionings over abstractions of a
/// PlanningSASTask [see the comments of PlanningSearchSolver]: its
/// projections on its interesting patterns, the Cartesian abstractions of
/// its landmark and goal subtasks, or both; the store of their tables, with
/// the factored view and the maps that it reads, the abstractions being
/// freed once the orders are computed
/** The abstraction of a landmark l that is not a fact of the goal is not
 * an abstraction of the task, whose goal need not make l true: its goal
 * distances bound the cost of reaching l, which a plan from a state s needs
 * only if l is not yet behind it. They are then counted only on the states
 * made of facts possibly before l [see
 * PlanningFactLandmarks::possibly_before()], i.e., reached by the relaxed
 * exploration from s0 with no operator that achieves l: since l is a
 * landmark of h^m with m = 1, these facts do not make the goal true, nor
 * does any state that they reach without such an operator, so that every
 * plan from s makes l true, its states staying among them until then. Each
 * other state maps to one more abstract state, a goal with a self-loop of
 * every operator that is not irrelevant, whose distance is thus 0 and
 * whose self-loops make the saturated costs of the abstraction \f$ \geq 0
 * \f$: the cost of the part of the plan after l, which the abstraction does
 * not see, is then \f$ \geq 0 \f$, and the distance of s is at most the
 * cost of the whole plan under the costs given to the abstraction. Counted
 * on every state, with no such self-loops, the abstraction of l would give
 * an operator that only moves away from l a saturated cost below 0, and
 * the abstractions after it costs above those of the operators: on x in
 * { 0 , 1 }, y in { 0 , 1 }, goal y = 1, operators x 0 -> 1 of cost 2,
 * x = 1 and y 0 -> 1 to x = 0 of cost 2, x = 1 and y 0 -> 1 of cost 3, the
 * landmark x = 1 gives the second operator -2, that of y = 1 sees it cost
 * 4, and the heuristic of s0 is 5 for an optimal cost of 4. */

class SCPHeuristic {
 public:

 using Store = pbefs::CostPartitionStore< TaskState >;
 using Projection = pbefs::ExplicitAbstraction< TaskState >;
 using Maps = pbefs::ProjectionMaps< SASFactoredView >;
 using CartMap = pbefs::CartesianMap< SASFactoredView >;

 /// the store of task, with at most orders orders (greedy or random) of
 /// the projections on the interesting patterns of at most size variables
 /// (none if size is 0) and, if cartesian, of the Cartesian abstractions
 /// of the landmark and goal subtasks within the limits, from the facts
 /// possibly before the landmark if pbinit [see subtasks()]; none added
 /// once left(), the seconds left, is not > 0
 template< class Left >
 SCPHeuristic( const PlanningSASTask & task , int size , bool cartesian ,
	       bool pbinit , const pbefs::CartesianLimits & limits ,
	       int orders , bool greedy , Left && left ) {
  // the integer costs as they are, the real ones in units of 2^-k
  unsigned k = 0;
  const double maxc = task.max_cost();
  if( ( ! task.integer_costs() ) && ( maxc > 0 ) && ( maxc < kMaxSCPOpCost ) )
   k = unsigned( std::floor( std::log2( kMaxSCPOpCost / maxc ) ) );
  const double scale = std::ldexp( 1.0 , int( k ) );
  f_view = std::make_unique< SASFactoredView >( task , k );
  const SASFactoredView & d = *f_view;
  const TaskState s0 = d.initial_state();

  // the abstractions that tell something: the projections, then the
  // Cartesian ones
  pbefs::ProjectionOptions po;
  po.reachable_only = true;
  po.max_states = kMaxSCPStates;
  std::vector< Projection > proj;
  std::vector< std::vector< std::uint32_t > > pats;
  std::vector< std::vector< std::int64_t > > h , scf;
  std::vector< std::int64_t > cost( d.num_operators() );
  for( std::uint32_t o = 0 ; o < cost.size() ; ++o )
   cost[ o ] = d.operator_cost( o );
  const std::span< const std::int64_t > c( cost );
  const auto keep = [ & ]( Projection && a ) {
   auto ha = pbefs::goal_distances( a , c );
   if( useless( a , ha , s0 ) )
    return( false );
   v_dead.push_back( pbefs::dead_ends( a ) );
   if( std::find( v_dead.back().begin() , v_dead.back().end() , 1 ) !=
       v_dead.back().end() )
    f_anydead = true;
   scf.push_back( pbefs::saturated_costs(
			 a , std::span< const std::int64_t >( ha ) ) );
   h.push_back( std::move( ha ) );
   proj.push_back( std::move( a ) );
   return( true );
   };
  pbefs::PatternOptions pat;
  pat.max_size = std::size_t( std::max( size , 0 ) );
  pat.max_states = kMaxSCPStates;
  pat.max_total = kMaxSCPTotal;
  if( size > 0 )
   for( auto & p : pbefs::interesting_patterns( d , pat ) )
    if( keep( pbefs::projection( d , p , po ) ) )
     pats.push_back( std::move( p ) );
  const std::size_t np = proj.size();
  if( cartesian ) {
   auto sub = subtasks( task , d , pbinit );
   auto cart = pbefs::additive_cartesian(
		  d , std::span< const pbefs::CartesianSubtask >( sub.tasks ) ,
		  c , limits );
   for( std::size_t i = 0 ; i < cart.size() ; ++i ) {
    auto & a = cart[ i ];
    GatedMap g( a.map() , sub.before[ i ] , a.size() );
    if( keep( g.gated() ? gated( a , g ) : a.explicit_abstraction() ) )
     v_cart.push_back( std::move( g ) );
    a.release_transitions();
    }
   }
  if( proj.empty() )
   return;
  std::vector< std::uint64_t > sizes;
  if( np > 0 ) {
   f_maps = std::make_unique< Maps >( d , pats , kMaxSCPStates );
   sizes = f_maps->sizes();
   }
  for( std::size_t i = np ; i < proj.size() ; ++i )
   sizes.push_back( proj[ i ].size() );
  f_store = std::make_unique< Store >(
	      std::move( sizes ) ,
	      [ this , np ]( const TaskState & s ,
			     std::span< std::uint64_t > r ) {
	       if( f_maps )
		( *f_maps )( s , r.first( np ) );
	       for( std::size_t j = 0 ; j < v_cart.size() ; ++j )
		r[ np + j ] = v_cart[ j ]( s );
	       } , task.integer_costs() );

  // the state at the end of a random walk from s0 of mean length
  // walk_length( h0 , mean cost ) [see pbefs::random_walk_state()]
  double mean = 0;
  for( std::uint32_t o = 0 ; o < task.num_operators() ; ++o )
   mean += task.operator_cost( o );
  if( task.num_operators() > 0 )
   mean /= double( task.num_operators() );
  std::vector< Word > w( std::max< std::size_t >( task.words() , 1 ) );
  std::vector< Word > wt( w.size() );
  std::vector< std::uint32_t > ops;
  const auto successors = [ & ]( const TaskState & s , auto && f ) {
   task.pack( s , w.data() );
   task.applicable( w.data() , ops );
   TaskState t;
   for( auto o : ops ) {
    std::copy( w.begin() , w.end() , wt.begin() );
    task.apply( o , wt.data() );
    task.unpack( wt.data() , t );
    f( t , task.operator_cost( o ) );
    }
   };
  const auto sample = [ & ]( std::mt19937_64 & gen , double h0 ) {
   return( pbefs::random_walk_state( s0 , successors ,
				     pbefs::walk_length( h0 , mean ) , gen ) );
   };

  if( greedy ) {
   pbefs::DiverseOrdersOptions opt;
   opt.samples = kSCPSamples;
   opt.max_candidates = std::size_t( std::max( orders - 1 , 0 ) );
   opt.max_time = std::isfinite( left() ) ? std::max( left() , 1e-9 ) : 0;
   opt.scale = scale;
   pbefs::diversify( *f_store , std::span< const Projection >( proj ) , c ,
		     s0 , sample , opt );
   return;
   }

  // random orders: the tables of one (none if a distance does not fit)
  std::mt19937_64 gen( 1 );
  const auto tables_of = [ & ]( void ) {
   const auto order = pbefs::random_order( proj.size() , gen() );
   try {
    return( pbefs::saturated_partition(
		     std::span< const Projection >( proj ) ,
		     std::span< const std::uint32_t >( order ) , c ) );
    }
   catch( const std::overflow_error & ) {
    return( std::vector< std::vector< std::int32_t > >() );
    }
   };
  auto first = tables_of();
  if( first.empty() )
   return;
  f_store->add_order( std::move( first ) , scale );
  const double h0 = f_store->value( s0 );
  if( ( orders <= 1 ) || ( ! std::isfinite( h0 ) ) )
   return;

  // an order is kept only if it raises the value of some sample
  std::vector< TaskState > samples( kSCPSamples );
  for( auto & x : samples )
   x = sample( gen , h0 );
  pbefs::DiverseOrders< TaskState > diverse(
		     *f_store , std::span< const TaskState >( samples ) );
  for( int i = 1 ; ( i < orders ) && ( left() > 0 ) ; ++i ) {
   auto t = tables_of();
   if( ! t.empty() )
    diverse.add_if_improves( std::move( t ) , scale );
   }
  }

 SCPHeuristic( const SCPHeuristic & ) = delete;

 SCPHeuristic & operator=( const SCPHeuristic & ) = delete;

 /// the heuristic of s, infinite_cost() for a dead end, 0 with no
 /// abstraction
 [[nodiscard]] double operator()( const TaskState & s ) const {
  return( f_store ? f_store->heuristic< double >( s ) : 0 );
  }

 /// true if some abstraction has an abstract state that reaches no
 /// abstract goal
 [[nodiscard]] bool has_dead_ends( void ) const {
  return( f_store && f_anydead );
  }

 /// true if s maps to an abstract state that reaches no abstract goal
 [[nodiscard]] bool dead_end( const TaskState & s ) const {
  thread_local std::vector< std::uint64_t > at;
  at.resize( v_dead.size() );
  f_store->abstract_states( s , std::span< std::uint64_t >( at ) );
  for( std::size_t j = 0 ; j < v_dead.size() ; ++j )
   if( ( at[ j ] < v_dead[ j ].size() ) && v_dead[ j ][ at[ j ] ] )
    return( true );
  return( false );
  }

 private:

 /// the map of a Cartesian abstraction, gated by the facts possibly before
 /// its landmark if any [see the comments of the class]: a state with
 /// another value of some variable maps to the abstract state out
 class GatedMap {
  public:

  GatedMap( CartMap map , const std::vector< std::vector< char > > & before ,
	    std::uint64_t out ) : f_map( std::move( map ) ) , f_out( out ) {
   for( std::uint32_t v = 0 ; v < before.size() ; ++v )
    if( std::find( before[ v ].begin() , before[ v ].end() , 0 ) !=
	before[ v ].end() )
     v_before.emplace_back( v , before[ v ] );
   f_gated = ! before.empty();
   }

  /// true if the map is gated
  [[nodiscard]] bool gated( void ) const { return( f_gated ); }

  /// the abstract state out of the states not possibly before
  [[nodiscard]] std::uint64_t out( void ) const { return( f_out ); }

  [[nodiscard]] std::uint64_t operator()( const TaskState & s ) const {
   for( const auto & [ v , b ] : v_before )
    if( ! b[ s[ v ] ] )
     return( f_out );
   return( f_map( s ) );
   }

  private:

  CartMap f_map;                ///< the map of the abstraction
  std::uint64_t f_out;          ///< the abstract state of the others
  bool f_gated = false;         ///< there is a landmark
  /// the variables some of whose values are not possibly before, with the
  /// values that are
  std::vector< std::pair< std::uint32_t , std::vector< char > > > v_before;
  };

 /// the export of the Cartesian abstraction a with the gate of g: one more
 /// abstract state g.out(), a goal with a self-loop of every operator that
 /// is not irrelevant [see the comments of the class]
 static Projection gated( const pbefs::CartesianAbstraction<
			   SASFactoredView > & a , const GatedMap & g ) {
  auto x = a.labelled_transitions();
  const int out = int( g.out() );         // the states of a, x.n
  x.n = out + 1;
  x.goal.resize( std::size_t( x.n ) , 0 );
  x.goal[ std::size_t( out ) ] = 1;
  for( std::size_t l = 0 ; l < x.tr.size() ; ++l )
   if( ! x.irrelevant[ l ] )
    x.tr[ l ].emplace_back( out , out );
  return( Projection( x , [ g ]( const TaskState & s ) {
   return( g( s ) );
   } ) );
  }

 /// true if the abstraction a, of goal distances h, gives 0 in the image
 /// of s0 and at both ends of each transition, i.e., for a projection, in
 /// each of its states reached from the image of s0 [see
 /// ProjectionOptions::reachable_only]
 static bool useless( const Projection & a ,
		      const std::vector< std::int64_t > & h ,
		      const TaskState & s0 ) {
  if( h[ a.abstract_state( s0 ) ] != 0 )
   return( false );
  bool zero = true;
  for( std::uint64_t b = 0 ; zero && ( b < a.size() ) ; ++b )
   a.for_each_labelled_predecessor( b , [ & ]( std::uint64_t x ,
					       std::uint32_t ) {
    zero = zero && ( h[ x ] == 0 ) && ( h[ b ] == 0 );
    } );
  return( zero );
  }

 std::unique_ptr< SASFactoredView > f_view;  ///< the factored view
 std::unique_ptr< Maps > f_maps;             ///< the maps of the patterns
 std::vector< GatedMap > v_cart;             ///< those of the Cartesian ones
 std::unique_ptr< Store > f_store;           ///< the tables
 std::vector< std::vector< char > > v_dead;  ///< the dead abstract states
 bool f_anydead = false;                     ///< some is a dead end
 };

/*--------------------------------------------------------------------------*/

/// the heuristic of the searches over the states of the task of a
/// PlanningBlock: the bound of the inner Solver of a copy of it per worker,
/// the potentials of its dual solutions, or the saturated cost
/// partitionings over its projections [see the comments of
/// PlanningSearchSolver]
class TaskHeuristic {
 public:

 TaskHeuristic( PlanningBlock * pb , void * owner ,
		const std::string & bscfg , double maxtime , int heur ,
		int maxpot , bool lastpot , bool integer , int tstate ,
		int tables , int lpmemo , bool nobudgets )
  : f_pb( pb ) , f_owner( owner ) , f_nobudgets( nobudgets ) ,
    f_bscfg( bscfg ) , f_maxtime( maxtime ) ,
    f_heur( heur ) , f_pots( maxpot ) ,
    f_start( std::chrono::steady_clock::now() ) , f_integer( integer ) ,
    f_lastpot( lastpot && ( heur == 1 ) ) ,
    f_tstate( std::max( tstate , 0 ) ) , f_tables( tables ) ,
    f_lpmemo( std::size_t( std::max( lpmemo , 0 ) ) ) {
  // the rows of a state go into the copy of its worker alone, so that the
  // dual solutions of two workers are of different relaxations
  f_pots.set_check( f_tstate == 0 );
  }

 /// with intPSSTRounds, at most rounds rounds of separation of the
 /// transport rows at the initial state [see
 /// PlanningBlock::separate_transport_rows()], each one solving the
 /// relaxation; the rows are kept, and every copy made afterwards has them
 void transport_root( int rounds ) {
  if( f_bscfg.empty() || ( f_heur < 0 ) || ( f_heur > 2 ) )
   return;
  auto & w = worker();
  w.x.assign( f_pb->get_Init().begin() , f_pb->get_Init().end() );
  w.pb->chg_init( w.x , Block::Range( 0 , w.x.size() ) );
  for( int k = 0 ; k < rounds ; ++k ) {
   std::vector< PlanningBlock::TransportCut > cuts;
   if( ! separate( w , cuts ) )
    break;
   v_tpool.insert( v_tpool.end() , cuts.begin() , cuts.end() );
   }
  }

 /// the transport rows of transport_root()
 [[nodiscard]] std::size_t transport_rows_root( void ) const {
  return( v_tpool.size() );
  }

 /// the transport rows of intPSSTState
 [[nodiscard]] std::uint64_t transport_rows_state( void ) const {
  return( f_trows );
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
  if( t.count() > f_slice )
   return( pbefs::infinite_cost< double >() );
  if( f_heur == 2 )
   return( cheap_heuristic( s ) );
  if( ( f_heur >= 3 ) && ( f_heur <= 5 ) ) {
   f_evaluated.fetch_add( 1 , std::memory_order_relaxed );
   return( f_scp ? ( *f_scp )( s ) : 0 );
   }
  // with intPSSMaxSCP, the look-up first: a dead end of the abstractions
  // needs no relaxation
  double h = 0;
  if( maxed() ) {
   h = ( *f_scp )( s );
   if( ( h == pbefs::infinite_cost< double >() ) || f_bscfg.empty() ) {
    f_evaluated.fetch_add( 1 , std::memory_order_relaxed );
    return( h );
    }
   }
  if( f_bscfg.empty() )
   return( 0 );
  return( std::max( h , relaxation( s , f_heur == 1 ) ) );
  }

 /// the maximum of the bounds of the dual solutions kept and, with
 /// intPSSLastPot, of the last one of the calling worker, and with
 /// intPSSMaxSCP of the cost partitionings
 [[nodiscard]] double cheap_heuristic( const TaskState & s ) const {
  const Worker * w = f_lastpot ? find_worker() : nullptr;
  double h = rounded( f_pots.bound( s , ( w && w->has_last ) ? & w->last
				                           : nullptr ) );
  if( maxed() )
   h = std::max( h , ( *f_scp )( s ) );
  return( h );
  }

 /// true if cheap_heuristic() is heuristic_or_dead() itself: with no inner
 /// Solver, both being 0 (or the cost partitionings), and before
 /// dblMaxTime and the end of the slice
 [[nodiscard]] bool cheap_exact( void ) const {
  return( f_bscfg.empty() && in_time() );
  }

 /// cheap_heuristic(), and whether it is heuristic_or_dead() itself: with
 /// cheap_exact(), on a dead end of the cost partitionings, and with the
 /// value of the relaxation in the memo of the calling worker, read with
 /// no change of its copy if it has no landmark rows [see intPSSLPMemo]
 [[nodiscard]] std::pair< double , bool > cheap_estimate(
					   const TaskState & s ) const {
  const double h = cheap_heuristic( s );
  if( cheap_exact() )
   return( std::make_pair( h , true ) );
  if( maxed() && ( h == pbefs::infinite_cost< double >() ) )
   return( std::make_pair( h , true ) );
  if( ( f_lpmemo > 0 ) && in_time() )
   if( Worker * w = find_worker() ; w && memo_on( *w ) &&
       ( ! w->pb->has_landmark_rows() ) ) {
    double v;
    if( look_up( *w , s , false , v ) )
     return( std::make_pair( std::max( h , v ) , true ) );
    }
  return( std::make_pair( h , false ) );
  }

 /// the states evaluated more than seconds after now (0 for no limit) are
 /// dead ends, until end_slice(), without stopping the solve
 void start_slice( double seconds ) const {
  const std::chrono::duration< double > t =
                               std::chrono::steady_clock::now() - f_start;
  f_slice = seconds > 0 ? t.count() + seconds : Inf< double >();
  }

 /// the end of start_slice()
 void end_slice( void ) const { f_slice = Inf< double >(); }

 /// with intPSSHeur 2, the dual solutions of the initial state and of n
 /// states at the end of random walks from it, of mean length the bound of
 /// the initial state over the mean cost [see pbefs::random_walk_state()]
 void sample( int n ) const {
  if( f_bscfg.empty() )
   return;
  TaskState s0 = f_pb->get_Init();
  f_pb->evaluate_axioms( s0 );
  const double h0 = relaxation( s0 , true );
  if( h0 == pbefs::infinite_cost< double >() )
   return;
  double mean = 0;
  for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
   mean += f_pb->get_Op( o ).f_cost;
  mean = f_pb->get_NOps() ? mean / f_pb->get_NOps() : 1;
  const auto successors = [ & ]( const TaskState & s , auto && f ) {
   for( Index o = 0 ; o < f_pb->get_NOps() ; ++o )
    if( f_pb->applicable( o , s ) ) {
     TaskState t = s;
     f_pb->apply_op( o , t );
     f( t , f_pb->get_Op( o ).f_cost );
     }
   };
  std::mt19937_64 gen( 1 );
  for( int k = 0 ; k < n ; ++k )
   ( void ) relaxation( pbefs::random_walk_state(
			 s0 , successors , pbefs::walk_length( h0 , mean ) ,
			 gen ) , true );
  }

 /// with intPSSHeur 3 to 5, the saturated cost partitionings over the
 /// projections of task on its interesting patterns of at most size
 /// variables (none if size is 0) and, if cartesian, over the Cartesian
 /// abstractions of its landmark and goal subtasks, from the facts possibly
 /// before the landmark if pbinit, of at most states abstract states in
 /// all, trans transitions each and time seconds in all (0 for no limit)
 /// within dblMaxTime, with at most orders orders, greedy or random
 void build_scp( const PlanningSASTask & task , int size , bool cartesian ,
		 bool pbinit , int states , int trans , double time ,
		 int orders , bool greedy ) {
  const auto elapsed = [ & ]( void ) {
   const std::chrono::duration< double > t =
                               std::chrono::steady_clock::now() - f_start;
   return( t.count() );
   };
  pbefs::CartesianLimits limits;
  limits.max_states = std::size_t( std::max( states , 1 ) );
  limits.max_transitions = std::size_t( std::max( trans , 1 ) );
  limits.max_time = time > 0 ? time : 0;
  if( f_maxtime < Inf< double >() ) {
   const double left = std::max( f_maxtime - elapsed() , 1e-9 );
   limits.max_time = limits.max_time > 0 ? std::min( limits.max_time , left )
                                         : left;
   }
  f_scp = std::make_unique< SCPHeuristic >( task , size , cartesian ,
					    pbinit , limits , orders , greedy ,
					    [ & ]() {
   return( f_maxtime - elapsed() );
   } );
  }

 [[nodiscard]] bool stopped( void ) const { return( f_stopped ); }

 /// true if the abstractions of intPSSHeur 3 to 5 prove some state a dead
 /// end [see SCPHeuristic::dead_end()]
 [[nodiscard]] bool has_dead_ends( void ) const {
  return( f_scp && f_scp->has_dead_ends() );
  }

 /// true if the abstractions prove s a dead end, has_dead_ends() being true
 [[nodiscard]] bool dead_end( const TaskState & s ) const {
  return( f_scp->dead_end( s ) );
  }

 [[nodiscard]] std::uint64_t evaluated( void ) const {
  return( f_evaluated );
  }

 /// the tables of intPSSDualTables kept, made of the last dual solution
 /// and refused [see PlanningSearchSolver::get_dual_tables_kept()]
 [[nodiscard]] std::array< std::uint64_t , 3 > tables( void ) const {
  return( std::array< std::uint64_t , 3 >{ f_tkept.load() , f_tlast.load() ,
					    f_pots.refused() } );
  }

 /// the values given by the memo of intPSSLPMemo
 [[nodiscard]] std::uint64_t memo_hits( void ) const {
  return( f_memohits );
  }

 private:

 /// true if the cost partitionings of intPSSMaxSCP are maxed with h
 [[nodiscard]] bool maxed( void ) const {
  return( f_scp && ( f_heur >= 0 ) && ( f_heur <= 2 ) );
  }

 /// true before dblMaxTime and the end of the slice
 [[nodiscard]] bool in_time( void ) const {
  const std::chrono::duration< double > t =
                               std::chrono::steady_clock::now() - f_start;
  return( ( t.count() <= f_maxtime ) && ( t.count() <= f_slice ) );
  }

 /// true if the memo of intPSSLPMemo is used with the copy of w: its
 /// matrix changes only by appended rows, and the state enters it only by
 /// the nodes of its factors and the sides of these rows
 [[nodiscard]] bool memo_on( const Worker & w ) const {
  return( ( f_lpmemo > 0 ) && ( f_tstate == 0 ) &&
	  ( w.pb->get_number_flows() > 0 ) && ( ! w.pb->get_stage_Block() ) );
  }

 /// writes into w.key the key of the right-hand sides of the relaxation of
 /// w in s, with those of the landmark rows if lm (after the change of the
 /// initial state of the copy to s) [see intPSSLPMemo], and true if it is
 /// in the memo of w, its value then in v
 bool look_up( Worker & w , const TaskState & s , bool lm ,
	       double & v ) const {
  const PlanningBlock & pb = *w.pb;
  const auto & cuts = pb.get_transport_cuts();
  const std::size_t nl = lm ? pb.get_landmarks().size() : 0;
  auto & k = w.key;
  k.clear();
  k.push_back( std::uint32_t( nl ) );
  k.push_back( std::uint32_t( cuts.size() ) );
  for( Index i = 0 ; i < pb.get_number_flows() ; ++i )
   k.push_back( std::uint32_t( pb.get_state_node( i , s ) ) );
  std::uint32_t word = 0;
  unsigned bit = 0;
  const auto put = [ & ]( bool b ) {
   if( b )
    word |= std::uint32_t( 1 ) << bit;
   if( ++bit == 32 ) {
    k.push_back( word );
    word = 0;
    bit = 0;
    }
   };
  for( std::size_t l = 0 ; l < nl ; ++l )
   put( pb.is_landmark_on( l ) );
  for( const auto & c : cuts )
   put( ( s[ c.f_u ] == c.f_b ) &&
	std::binary_search( c.f_S.begin() , c.f_S.end() , s[ c.f_v ] ) );
  for( Index r = 0 ; r < pb.get_visit_rows().size() ; ++r )
   if( const auto [ v , d ] = pb.get_visit_row_fact( r ) ;
       v < Inf< Index >() )
    put( s[ v ] == d );
  if( bit > 0 )
   k.push_back( word );
  const auto it = w.memo.find( k );
  if( it == w.memo.end() )
   return( false );
  v = it->second;
  f_memohits.fetch_add( 1 , std::memory_order_relaxed );
  return( true );
  }

 /// the bound of the inner Solver from s, infinite_cost() if it finds no
 /// plan, its dual solution kept if keep
 double relaxation( const TaskState & s , bool keep ) const {
  auto & w = worker();
  ++f_evaluated;
  // the memo before the change of the copy if the key does not need it
  const bool memo = memo_on( w );
  const bool lm = w.pb->has_landmark_rows();
  double v;
  if( memo && ( ! lm ) && look_up( w , s , false , v ) )
   return( v );
  w.x.assign( s.begin() , s.end() );
  if( f_pb->has_axioms() )  // the derived variables are not free
   for( Index k = 0 ; k < w.x.size() ; ++k )
    if( f_pb->is_derived( k ) )
     w.x[ k ] = int( f_pb->get_Init()[ k ] );
  w.pb->chg_init( w.x , Block::Range( 0 , w.x.size() ) );
  if( memo && lm && look_up( w , s , true , v ) )
   return( v );
  const double h = solved( w , s , keep );
  if( memo && ( w.memo.size() < f_lpmemo ) )
   w.memo.emplace( w.key , h );
  return( h );
  }

 /// relaxation() once the copy of w has s as its initial state
 double solved( Worker & w , const TaskState & s , bool keep ) const {
  int st = solve( w );
  for( int k = 0 ; ( k < f_tstate ) && ( st < Solver::kError ) &&
	          ( st != Solver::kInfeasible ) ; ++k ) {
   std::vector< PlanningBlock::TransportCut > cuts;
   if( ! separate( w , cuts , false ) )
    break;
   f_trows.fetch_add( cuts.size() , std::memory_order_relaxed );
   st = solve( w );
   }
  if( ( st == Solver::kInfeasible ) || ( st == Solver::kUnbounded ) )
   return( pbefs::infinite_cost< double >() );
  const double lb = w.solver->get_lb();
  if( ! ( lb > -Inf< double >() ) )
   return( 0 );
  // the dual solution is read only if it is kept
  const bool arch = keep && f_pots.open();
  if( arch || ( keep && f_lastpot ) ) {
   auto cda = dynamic_cast< CDASolver * >( w.solver );
   if( ! cda )
    throw( std::invalid_argument( "PlanningSearchSolver: the inner Solver "
				  "gives no dual solution, it is not a "
				  "CDASolver" ) );
   // with no dual solution (e.g., a relaxation solved as a MIP) there is
   // no potential to keep, the bound lb being valid all the same; with
   // intPSSDualTables, the dual solution kept (bit 0) and the last one
   // (bit 1) are reweighted into their tables, a copy being kept if only
   // one of them is
   w.has_last = false;
   if( cda->has_dual_solution() ) {
    cda->get_dual_solution();
    f_pots.read( *w.pb , s , lb , w.last );
    w.has_last = f_lastpot;
    const bool tarch = arch && ( f_tables & 1 );
    const bool tlast = f_lastpot && ( f_tables & 2 );
    const auto keep_pot = [ & ]( const Pot & p ) {
     if( f_pots.add( p ) && p.t )
      f_tkept.fetch_add( 1 , std::memory_order_relaxed );
     };
    if( tarch && ( tlast || ! f_lastpot ) ) {
     if( f_pots.reweight( *w.pb , w.last ) && tlast )
      f_tlast.fetch_add( 1 , std::memory_order_relaxed );
     keep_pot( w.last );
     }
    else {
     if( tarch ) {
      Pot t = w.last;
      f_pots.reweight( *w.pb , t );
      keep_pot( t );
      }
     else
      if( arch )
       keep_pot( w.last );
     if( tlast && f_pots.reweight( *w.pb , w.last ) )
      f_tlast.fetch_add( 1 , std::memory_order_relaxed );
     }
    }
   }
  return( rounded( lb ) );
  }

 /// the status of the inner Solver of w, which throws if it is an error;
 /// kLowPrecision is not, since its lower bound is still a bound
 static int solve( Worker & w ) {
  const int st = w.solver->compute();
  if( ( st == Solver::kInfeasible ) || ( st == Solver::kUnbounded ) ||
      ( st == Solver::kLowPrecision ) )
   return( st );
  if( ( st < Solver::kOK ) || ( st >= Solver::kError ) )
   throw( std::logic_error( "PlanningSearchSolver: the inner Solver has "
			    "returned " + std::to_string( st ) ) );
  return( st );
  }

 /// if solved (otherwise solves first), the transport rows violated by the
 /// operator counts of the relaxation of w into cuts, added to its copy;
 /// false if there are none, or the relaxation has no solution
 static bool separate( Worker & w ,
		       std::vector< PlanningBlock::TransportCut > & cuts ,
		       bool solve_first = true ) {
  if( solve_first ) {
   const int st = solve( w );
   if( ( st == Solver::kInfeasible ) || ( st == Solver::kUnbounded ) )
    return( false );
   }
  w.solver->get_var_solution();
  const Index no = w.pb->get_NOps();
  thread_local std::vector< double > Y;
  Y.resize( no );
  for( Index o = 0 ; o < no ; ++o )
   Y[ o ] = w.pb->get_x( o ).get_value();
  w.pb->separate_transport_rows( Y , cuts );
  if( cuts.empty() )
   return( false );
  w.pb->add_transport_rows( cuts );
  return( true );
  }

 /// a bound rounded up if the costs are integer, and not negative
 [[nodiscard]] double rounded( double h ) const {
  if( f_integer )
   h = std::ceil( h - 1e-6 );
  return( std::max( h , 0.0 ) );
  }

 /// the Worker of the calling thread, nullptr if it has none yet
 [[nodiscard]] Worker * find_worker( void ) const {
  const auto & c = cache();
  return( c.first == f_id ? c.second : nullptr );
  }

 /// the Worker of the calling thread, made at its first call outside the
 /// lock, which only guards the list of the Worker
 Worker & worker( void ) const {
  if( auto w = find_worker() )
   return( *w );
  auto w = make_worker();
  auto p = w.get();
  {
   std::lock_guard< std::mutex > lock( f_mutex );
   v_workers.push_back( std::move( w ) );
   }
  cache() = { f_id , p };
  return( *p );
  }

 /// the Worker last made or found by the calling thread, with the identity
 /// of its TaskHeuristic, which no other one ever has
 static std::pair< std::uint64_t , Worker * > & cache( void ) {
  thread_local std::pair< std::uint64_t , Worker * > c( 0 , nullptr );
  return( c );
  }

 /// a new identity of a TaskHeuristic
 static std::uint64_t new_id( void ) {
  static std::atomic< std::uint64_t > next = 1;
  return( next.fetch_add( 1 , std::memory_order_relaxed ) );
  }

 /// a copy and its inner Solver: the copy has the structure of the
 /// PlanningBlock as it is now and a clone of its BlockConfig [see
 /// PlanningBlock::get_configured_copy()], and a call that throws leaves no
 /// half Worker; it is made with the PlanningBlock read_lock()-ed with the
 /// identity of the Solver, unless it owns it already, and
 /// std::runtime_error is thrown if it cannot. The copy has no weights
 /// [see Block::set_objective_weight()]: that of the PlanningBlock is not
 /// seen by a Solver attached to it, and those of its sub-Block, which the
 /// PlanningBlock never gives, are not in the task that the search solves,
 /// whose costs are those of the operators
 [[nodiscard]] std::unique_ptr< Worker > make_worker( void ) const {
  auto w = std::make_unique< Worker >();
  {
   BlockLock lck( f_pb , f_owner , true );
   if( ! lck )
    throw( std::runtime_error( "PlanningSearchSolver: unable to lock the "
			       "PlanningBlock to copy it" ) );
   w->pb.reset( f_pb->get_configured_copy() );
   if( f_nobudgets )  // the relaxation of the task, whatever the budgets
    w->pb->set_operator_budgets( {} );
   }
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
  w->pb->add_transport_rows( v_tpool );
  return( w );
  }

 PlanningBlock * f_pb;
 void * f_owner;  ///< the identity of the Solver [see Solver::id()]
 bool f_nobudgets;  ///< the copies have no budgets [see intPSSFrontier]
 std::string f_bscfg;
 double f_maxtime;
 int f_heur;
 mutable Potentials f_pots;
 std::chrono::steady_clock::time_point f_start;
 bool f_integer;
 bool f_lastpot;
 const std::uint64_t f_id = new_id();
 mutable std::mutex f_mutex;
 mutable std::vector< std::unique_ptr< Worker > > v_workers;
 std::unique_ptr< SCPHeuristic > f_scp;
 mutable std::atomic< std::uint64_t > f_evaluated = 0;
 mutable std::atomic< bool > f_stopped = false;
 int f_tstate;                                         ///< intPSSTState
 mutable std::atomic< std::uint64_t > f_tkept = 0;  ///< see tables()
 mutable std::atomic< std::uint64_t > f_tlast = 0;  ///< see tables()
 int f_tables;                                         ///< intPSSDualTables
 std::vector< PlanningBlock::TransportCut > v_tpool;  ///< transport_root()
 mutable std::atomic< std::uint64_t > f_trows = 0;     ///< intPSSTState
 mutable double f_slice = Inf< double >();  ///< the end of the slice
 std::size_t f_lpmemo;                      ///< intPSSLPMemo
 mutable std::atomic< std::uint64_t > f_memohits = 0;  ///< memo_hits()
 };

/*--------------------------------------------------------------------------*/

/// the strong stubborn sets as the pruning of the successors of a SASDomain
/// [see SuccessorPruning and PlanningSASTask::strong_stubborn_set()],
/// given up for good if after kCheck states it has removed less than the
/// fraction kRatio of the applicable operators [see PruningSwitchOff]
class StubbornPruning {
 public:

 static constexpr std::uint64_t kCheck = 1000;  ///< the states checked
 static constexpr double kRatio = 0.2;          ///< the least pruning

 /// writes into ops the operators of app, those applicable to s, in a
 /// strong stubborn set of s and returns true, or returns false, ops
 /// empty, if s is a goal or the pruning has been given up
 template< class D >
 bool select( const D & d , const typename D::state_type & s ,
	      const pbefs::ApplicableOperators< D > & app ,
	      std::vector< std::uint32_t > & ops ) const {
  ops.clear();
  if( f_off.off() || d.task().is_goal( s.data() ) )
   return( false );
  const auto all = app.get();
  ops.assign( all.begin() , all.end() );
  d.task().strong_stubborn_set( s.data() , ops );
  if( f_off.counting() )
   f_off.record( all.size() , ops.size() );
  return( true );
  }

 /// the counters
 [[nodiscard]] pbefs::PruningStats stats( void ) const noexcept {
  return( f_off.stats() );
  }

 private:

 pbefs::PruningSwitchOff f_off{ true , kRatio , kCheck , true };
 };

/*--------------------------------------------------------------------------*/

/// the counts of the operators of finite budget of a PlanningSASTask [see
/// PlanningBlock::set_operator_budgets()] in a state of the search, each in
/// the bits that its budget needs, packed in words after the words() of the
/// state of the task
class BudgetCounters {
 public:

 BudgetCounters( const PlanningSASTask & task , const PlanningBlock & pb )
  : f_base( task.words() ) {
  const auto no = task.num_operators();
  v_slot.assign( no , kFree );
  unsigned shift = 64;  // a new word at the first counter
  for( std::uint32_t o = 0 ; o < no ; ++o ) {
   const double b = pb.get_operator_budget( task.pb_operator( o ) );
   if( b == Inf< double >() )
    continue;
   f_active = true;
   if( b < 1 ) {
    v_slot[ o ] = kZero;
    continue;
    }
   const auto ub = std::uint64_t( std::min( b , 0x1p62 ) );
   const auto bits = unsigned( std::bit_width( ub ) );
   if( shift + bits > 64 ) {
    ++f_words;
    shift = 0;
    }
   v_slot[ o ] = std::uint32_t( v_field.size() );
   v_field.push_back( { f_base + f_words - 1 , shift ,
			( Word( 1 ) << bits ) - 1 , ub , o } );
   shift += bits;
   }
  }

 /// whether some operator has a finite budget
 [[nodiscard]] bool active( void ) const { return( f_active ); }

 /// the words of the counts
 [[nodiscard]] std::size_t words( void ) const { return( f_words ); }

 /// the number of counts, one per operator of finite positive budget
 [[nodiscard]] std::size_t size( void ) const { return( v_field.size() ); }

 /// the operator of the task of the k-th count
 [[nodiscard]] std::uint32_t op( std::size_t k ) const {
  return( v_field[ k ].op );
  }

 /// whether the operator o may still be applied in the state s
 [[nodiscard]] bool allowed( const Word * s , std::uint32_t o ) const {
  const auto k = v_slot[ o ];
  if( k == kFree )
   return( true );
  if( k == kZero )
   return( false );
  const auto & f = v_field[ k ];
  return( ( ( s[ f.word ] >> f.shift ) & f.mask ) < f.budget );
  }

 /// counts one more application of o in s, which allowed() permits
 void add( Word * s , std::uint32_t o ) const {
  if( const auto k = v_slot[ o ] ; k < kZero ) {
   const auto & f = v_field[ k ];
   s[ f.word ] += Word( 1 ) << f.shift;
   }
  }

 /// the counts in s, in the order of op()
 [[nodiscard]] std::vector< std::uint64_t > counts( const Word * s ) const {
  std::vector< std::uint64_t > c( v_field.size() );
  for( std::size_t k = 0 ; k < c.size() ; ++k ) {
   const auto & f = v_field[ k ];
   c[ k ] = ( s[ f.word ] >> f.shift ) & f.mask;
   }
  return( c );
  }

 /// h mixed with the words of the counts in s
 [[nodiscard]] std::uint64_t hash( const Word * s , std::uint64_t h ) const {
  for( std::size_t i = f_base ; i < f_base + f_words ; ++i ) {
   h ^= s[ i ] + 0x9e3779b97f4a7c15ULL + ( h << 6 ) + ( h >> 2 );
   h *= 0xbf58476d1ce4e5b9ULL;
   }
  return( h ^ ( h >> 31 ) );
  }

 private:

 static constexpr std::uint32_t kFree = ~std::uint32_t( 0 );  ///< no budget
 static constexpr std::uint32_t kZero = kFree - 1;           ///< budget 0

 /// a count: its word, shift and mask, the budget and the operator
 struct Field {
  std::size_t word;
  unsigned shift;
  Word mask;
  std::uint64_t budget;
  std::uint32_t op;
  };

 std::size_t f_base;                 ///< the words of the state of the task
 std::size_t f_words = 0;            ///< those of the counts
 bool f_active = false;              ///< see active()
 std::vector< std::uint32_t > v_slot;  ///< the count of each operator
 std::vector< Field > v_field;       ///< the counts
 };

/*--------------------------------------------------------------------------*/

/// the operators of a PlanningSASTask blocked by their budget in an expanded
/// state [see intPSSFrontier], shared by the workers
class Frontier {
 public:

 explicit Frontier( std::size_t n ) : v_flag( n ) {}

 /// records the operator o
 void record( std::uint32_t o ) {
  if( ! v_flag[ o ].load( std::memory_order_relaxed ) )
   v_flag[ o ].store( 1 , std::memory_order_relaxed );
  }

 /// whether the operator o has been recorded
 [[nodiscard]] bool blocked( std::uint32_t o ) const {
  return( v_flag[ o ].load( std::memory_order_relaxed ) != 0 );
  }

 private:

 std::vector< std::atomic< char > > v_flag;
 };

/*--------------------------------------------------------------------------*/

/// the type in which the nodes of the searches of a SASDomain of costs Cost
/// store g and h: 32 bits for the integer costs
template< class Cost >
struct SASStoredCost {};

template<>
struct SASStoredCost< std::int64_t > {
 using stored_cost_type = std::int32_t;
 };

/*--------------------------------------------------------------------------*/

/// the domain of the A* and HDA* searches over the states of a
/// PlanningSASTask, packed in a State (an array of words, or a vector of
/// them) with the BudgetCounters after them, at the costs of type Cost
/// (std::int64_t if the costs of the operators are integer, double
/// otherwise), whose heuristic is that of a TaskHeuristic on the values of
/// the variables and whose successors the searches prune by the
/// StubbornPruning, if any; an operator at its budget is not applied, and
/// recorded in the Frontier, if any
template< class State , class Cost >
class SASDomain : public SASStoredCost< Cost > {
 public:

 using state_type = State;
 using cost_type = Cost;
 using operator_type = std::uint32_t;

 SASDomain( const PlanningSASTask & task , const TaskHeuristic & heur ,
	    const StubbornPruning * pruning , const BudgetCounters & bud ,
	    Frontier * front )
  : f_task( task ) , f_heur( heur ) , f_pruning( pruning ) , f_bud( bud ) ,
    f_front( front ) {}

 [[nodiscard]] State initial_state( void ) const {
  State s = make();
  f_task.initial_state( s.data() );
  return( s );
  }

 [[nodiscard]] bool is_goal( const State & s ) const {
  return( f_task.is_goal( s.data() ) );
  }

 [[nodiscard]] Cost heuristic_or_dead( const State & s ) const {
  return( cost( f_heur.heuristic_or_dead( values( s ) ) ) );
  }

 [[nodiscard]] Cost heuristic( const State & s ) const {
  const Cost h = heuristic_or_dead( s );
  return( h == pbefs::infinite_cost< Cost >() ? Cost( 0 ) : h );
  }

 [[nodiscard]] Cost cheap_heuristic( const State & s ) const {
  return( cost( f_heur.cheap_heuristic( values( s ) ) ) );
  }

 /// the cheap heuristic, exact if it is the heuristic itself [see
 /// TaskHeuristic::cheap_estimate()]
 [[nodiscard]] pbefs::CheapEstimate< Cost > cheap_estimate( const State & s )
  const {
  const auto [ h , exact ] = f_heur.cheap_estimate( values( s ) );
  return( pbefs::CheapEstimate< Cost >{ cost( h ) , exact } );
  }

 [[nodiscard]] std::uint64_t hash( const State & s ) const {
  const auto h = f_task.hash( s.data() );
  return( f_bud.words() ? f_bud.hash( s.data() , h ) : h );
  }

 /// the task
 [[nodiscard]] const PlanningSASTask & task( void ) const { return( f_task ); }

 /// the pruning of the successors, nullptr if off
 [[nodiscard]] const StubbornPruning * pruning( void ) const noexcept {
  return( f_pruning );
  }

 /// the successors of s, all of them, without their heuristic
 template< class F >
 void for_each_successor_state( const State & s , F && f ) const {
  thread_local std::vector< std::uint32_t > ops;
  f_task.applicable( s.data() , ops );
  within_budgets( s , ops );
  for( auto o : ops )
   f( successor( s , o ) , Cost( f_task.operator_cost( o ) ) );
  }

 /// appends to ops the operators applicable to s within their budgets, by
 /// increasing index
 void applicable_operators( const State & s ,
			    std::vector< std::uint32_t > & ops ) const {
  if( ops.empty() && ( ! f_bud.active() ) ) {
   f_task.applicable( s.data() , ops );
   return;
   }
  thread_local std::vector< std::uint32_t > more;
  f_task.applicable( s.data() , more );
  within_budgets( s , more );
  ops.insert( ops.end() , more.begin() , more.end() );
  }

 /// the successors of s by the operators ops, applicable to s, without
 /// their heuristic
 template< class F >
 void for_each_successor_of( const State & s ,
			     std::span< const std::uint32_t > ops ,
			     F && f ) const {
  for( auto o : ops )
   f( successor( s , o ) , Cost( f_task.operator_cost( o ) ) );
  }

 /// the successors of s, with their heuristic
 template< class F >
 void for_each_successor( const State & s , Cost , F && f ) const {
  for_each_successor_state( s , [ & ]( const State & t , Cost c ) {
   f( t , c , heuristic( t ) );
   } );
  }

 /// the values of the variables in s
 [[nodiscard]] TaskState unpack( const State & s ) const {
  TaskState x;
  f_task.unpack( s.data() , x );
  return( x );
  }

 /// the counts of the operators of finite budget in s [see
 /// BudgetCounters::counts()]
 [[nodiscard]] std::vector< std::uint64_t > counts( const State & s ) const {
  return( f_bud.counts( s.data() ) );
  }

 private:

 /// removes from ops, applicable to s, the operators at their budget,
 /// recording them in the Frontier, if any
 void within_budgets( const State & s ,
		      std::vector< std::uint32_t > & ops ) const {
  if( ! f_bud.active() )
   return;
  std::erase_if( ops , [ & ]( std::uint32_t o ) {
   if( f_bud.allowed( s.data() , o ) )
    return( false );
   if( f_front )
    f_front->record( o );
   return( true );
   } );
  }

 /// the state reached from s by the operator o, applicable to s
 [[nodiscard]] State successor( const State & s , std::uint32_t o ) const {
  State t = s;
  f_task.apply( o , t.data() );
  f_bud.add( t.data() , o );
  return( t );
  }

 /// a state of all zeros, of the words of the task and of the counts
 [[nodiscard]] State make( void ) const {
  if constexpr( std::is_same_v< State , std::vector< Word > > )
   return( State( f_task.words() + f_bud.words() , Word( 0 ) ) );
  else
   return( State{} );
  }

 /// the values of the variables in s, in a buffer of the calling thread
 [[nodiscard]] const TaskState & values( const State & s ) const {
  thread_local TaskState x;
  f_task.unpack( s.data() , x );
  return( x );
  }

 /// a heuristic value as a Cost, the infinite one kept
 [[nodiscard]] static Cost cost( double h ) {
  if( h == pbefs::infinite_cost< double >() )
   return( pbefs::infinite_cost< Cost >() );
  if constexpr( std::is_integral_v< Cost > )
   return( Cost( std::min( h , double( kMaxIntCost ) ) ) );
  else
   return( h );
  }

 const PlanningSASTask & f_task;
 const TaskHeuristic & f_heur;
 const StubbornPruning * f_pruning;
 const BudgetCounters & f_bud;
 Frontier * f_front;
 };

/*--------------------------------------------------------------------------*/

/// the satisficing search before A* [see intPSSUBSearch]
struct UBPhase {
 int search = 0;                         ///< intPSSUBSearch, 0 for none
 double time = 0;                        ///< dblPSSUBTime, 0 = no limit
 double weight = 2;                      ///< dblPSSUBWeight
 };

/// what a search returns to compute()
struct Outcome {
 bool solved = false;                    ///< an optimal plan has been found
 bool node_limit = false;                ///< intMaxIter states were stored
 std::vector< TaskState > path;          ///< the states along the plan,
                                         ///< optimal if solved
 /// the counts of the operators of finite budget along the plan [see
 /// BudgetCounters::counts()], empty if there are none
 std::vector< std::vector< std::uint64_t > > used;
 std::uint64_t expanded = 0;             ///< the states expanded
 std::size_t bytes_nodes = 0;            ///< the bytes of the nodes
 std::size_t bytes_closed = 0;           ///< those of CLOSED
 std::size_t bytes_open = 0;             ///< those of OPEN at its largest
 double ub_cost = Inf< double >();       ///< the plan of the UBPhase
 double ub_secs = 0;                     ///< its seconds
 std::uint64_t ub_expanded = 0;          ///< its states expanded
 std::uint64_t ub_evaluated = 0;         ///< its evaluations of h
 };

/// A* (HDA* on threads > 1 workers) over the states of task and the counts
/// of bud packed in a State, at the costs of type Cost, with the bucket
/// queue of the indices of the nodes as the OPEN list if Buckets (integer
/// costs only), the heap otherwise, and CLOSED sized at the start for limit
/// nodes (per worker) if limit > 0; with deadends, the states that the
/// abstractions of heur prove dead ends are not generated [see
/// TaskHeuristic::has_dead_ends()]; with ub.search > 0, after the
/// satisficing search of ub and below the cost of its plan, if any; the
/// operators blocked by their budget are recorded in front, if not nullptr
template< class State , class Cost , bool Buckets >
Outcome search( const PlanningSASTask & task , const TaskHeuristic & heur ,
		const StubbornPruning * pruning , unsigned threads ,
		bool lazy , std::size_t limit , bool deadends ,
		const UBPhase & ub , const BudgetCounters & bud ,
		Frontier * front )
{
 using D = SASDomain< State , Cost >;
 using SolutionT = pbefs::Solution< State , Cost >;
 static_assert( std::is_integral_v< Cost > || ( ! Buckets ) ,
		"search: the bucket queue needs integer costs" );
 Outcome r;
 bool proven = false;  // the plan of the UBPhase is proven optimal
 const auto solve = [ & ]< class W >( const W & w ) -> SolutionT {
  using NodeT = pbefs::search_node_t< W >;
  using Open = std::conditional_t< Buckets ,
				   pbefs::IndexBucketOpenList< NodeT > ,
				   pbefs::HeapOpenList< NodeT > >;
  // A* or HDA*, below u (if finite) after the UBPhase, within t seconds
  // (0: no limit) and until stop is set, if given
  const auto optimal = [ & ]( double u , double t ,
			      const std::atomic< bool > * stop ) -> SolutionT {
   const auto bound = [ & ]( pbefs::SearchOptions & o ) {
    o.time_limit = t;
    if( ub.search > 0 ) {
     o.bound_mode = pbefs::BoundMode::prove;
     o.upper_bound = u;
     }
    };
   if( threads > 1 ) {
    pbefs::HDAOptions o;
    o.threads = threads;
    o.lazy_heuristic = lazy;
    o.node_limit = limit;
    o.expected_nodes = limit;
    bound( o );
    const pbefs::StateHashDistribution< W > dist( w );
    pbefs::HDAStar< W , pbefs::StateHashDistribution< W > ,
		    ADS::ThreadPool , Open > s( w , dist , o );
    s.set_stop( stop );
    return( s.solve() );
    }
   pbefs::SearchOptions o;
   o.node_limit = limit;
   o.expected_nodes = limit;
   o.lazy_heuristic = lazy;
   o.goal_at_generation = true;
   bound( o );
   pbefs::AStar< W , Open > s( w , o );
   s.set_stop( stop );
   return( s.solve() );
   };
  if( ub.search <= 0 )
   return( optimal( Inf< double >() , 0 , nullptr ) );

  // the UBPhase, then A* given the cost of its plan
  pbefs::GreedyOptions go;
  go.evaluation = pbefs::GreedyEvaluation::lazy;
  if( ub.search == 2 )
   go.weight = ub.weight;
  go.node_limit = limit;
  auto first = pbefs::greedy_step( w , go , "upper bound" );
  first.run = [ & , run = std::move( first.run ) ]( double u , double t ,
				const std::atomic< bool > * stop ) {
   const auto e0 = heur.evaluated();
   const auto t0 = std::chrono::steady_clock::now();
   heur.start_slice( ub.time );
   auto x = run( u , t , stop );
   heur.end_slice();
   const std::chrono::duration< double > dt =
                                   std::chrono::steady_clock::now() - t0;
   r.ub_secs = dt.count();
   r.ub_expanded = x.stats.expanded;
   r.ub_evaluated = heur.evaluated() - e0;
   if( x.solved() )
    r.ub_cost = double( x.cost );
   return( x );
   };
  std::vector< pbefs::PortfolioStep< State , Cost > > steps;
  steps.push_back( std::move( first ) );
  steps.push_back( { "optimal" , optimal , true } );
  pbefs::PortfolioSearch< State , Cost > p( std::move( steps ) );
  auto x = p.solve();
  // A* proves optimal the plan it returns, and that of the UBPhase if it
  // finds none cheaper, unless dblMaxTime has made its states dead ends
  const auto & oc = p.outcomes();
  const auto st = oc.back().status;
  proven = ( oc.size() == 2 ) &&
           ( ( st == pbefs::Status::solved ) ||
             ( ( st == pbefs::Status::bound_optimal ) && ! heur.stopped() ) );
  r.node_limit = ( st == pbefs::Status::node_limit );
  // the memory of the search that took the most, each freeing its own
  x.stats.bytes_nodes = x.stats.bytes_closed = x.stats.bytes_open = 0;
  for( const auto & o : oc ) {
   x.stats.bytes_nodes = std::max( x.stats.bytes_nodes ,
				   o.stats.bytes_nodes );
   x.stats.bytes_closed = std::max( x.stats.bytes_closed ,
				    o.stats.bytes_closed );
   x.stats.bytes_open = std::max( x.stats.bytes_open , o.stats.bytes_open );
   }
  return( x );
  };

 // the searches see the stubborn sets of both domains, checked here, as
 // in the lambda solve the check makes Clang 18 crash
 static_assert( pbefs::PruningDomain< D > &&
		pbefs::PruningDomain< pbefs::DeadEndPruningDomain< D > > ,
		"search: the searches do not see the stubborn sets" );
 const D d( task , heur , pruning , bud , front );
 SolutionT sol;
 if( deadends && heur.has_dead_ends() ) {
  // one source: 1 for the states that an abstraction proves dead ends
  pbefs::DeadEndStore< State > store;
  store.publish( [ & task , & heur ]( const State & s ) {
   thread_local TaskState x;
   task.unpack( s.data() , x );
   return( std::uint64_t( heur.dead_end( x ) ? 1 : 0 ) );
   } , std::vector< char >{ 0 , 1 } );
  const pbefs::DeadEndPruningDomain< D > w( d , store );
  sol = solve( w );
  }
 else
  sol = solve( d );
 if( ub.search > 0 )
  r.solved = proven && sol.solved();
 else {
  r.solved = sol.solved();
  r.node_limit = ( sol.status == pbefs::Status::node_limit );
  }
 r.expanded = sol.stats.expanded;
 r.bytes_nodes = sol.stats.bytes_nodes;
 r.bytes_closed = sol.stats.bytes_closed;
 r.bytes_open = sol.stats.bytes_open;
 if( sol.solved() )
  for( const auto & s : sol.path ) {
   r.path.push_back( d.unpack( s ) );
   if( bud.size() )
    r.used.push_back( d.counts( s ) );
   }
 return( r );
 }

/// search() with the State of the words of task and of the counts of bud,
/// from an array of 1 to 8 words to a vector of them
template< class Cost , bool Buckets >
Outcome search_words( const PlanningSASTask & task ,
		      const TaskHeuristic & heur ,
		      const StubbornPruning * pruning , unsigned threads ,
		      bool lazy , std::size_t limit , bool deadends ,
		      const UBPhase & ub , const BudgetCounters & bud ,
		      Frontier * front )
{
 const auto run = [ & ]< class State >( void ) {
  return( search< State , Cost , Buckets >( task , heur , pruning , threads ,
					    lazy , limit , deadends , ub ,
					    bud , front ) );
  };
 const auto w = task.words() + bud.words();
 if( w <= 1 )
  return( run.template operator()< std::array< Word , 1 > >() );
 if( w == 2 )
  return( run.template operator()< std::array< Word , 2 > >() );
 if( w == 3 )
  return( run.template operator()< std::array< Word , 3 > >() );
 if( w == 4 )
  return( run.template operator()< std::array< Word , 4 > >() );
 if( w <= 6 )
  return( run.template operator()< std::array< Word , 6 > >() );
 if( w <= 8 )
  return( run.template operator()< std::array< Word , 8 > >() );
 return( run.template operator()< std::vector< Word > >() );
 }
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
  case( intMaxIter ):     f_maxiter = value; return;
  case( intMaxThread ):   f_maxthread = value; return;
  case( intPSSHeur ):     f_heur = value; return;
  case( intPSSMaxPot ):   f_maxpot = value; return;
  case( intPSSSample ):   f_sample = value; return;
  case( intPSSStubborn ): f_stubborn = value; return;
  case( intPSSSCPSize ):  f_scpsize = value; return;
  case( intPSSSCPOrders ): f_scporders = value; return;
  case( intPSSSCPGreedy ): f_scpgreedy = value; return;
  case( intPSSCartStates ): f_cartstates = value; return;
  case( intPSSCartTrans ): f_carttrans = value; return;
  case( intPSSCartInit ): f_cartinit = value; return;
  case( intPSSDeadEnds ): f_deadends = value; return;
  case( intPSSLastPot ):  f_lastpot = value; return;
  case( intPSSUBSearch ): f_ubsearch = value; return;
  case( intPSSTRounds ):  f_troots = value; return;
  case( intPSSTState ):   f_tstate = value; return;
  case( intPSSDualTables ): f_dualtables = value; return;
  case( intPSSMaxSCP ):   f_maxscp = value; return;
  case( intPSSLPMemo ):   f_lpmemo = value; return;
  case( intPSSFrontier ): f_frontier = value; return;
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
 switch( par ) {
  case( dblPSSCartTime ): f_carttime = value; return;
  case( dblPSSUBTime ):   f_ubtime = value; return;
  case( dblPSSUBWeight ): f_ubweight = value; return;
  default: Solver::set_par( par , value );
  }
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
  case( intMaxIter ):     return( f_maxiter );
  case( intMaxThread ):   return( f_maxthread );
  case( intPSSHeur ):     return( f_heur );
  case( intPSSMaxPot ):   return( f_maxpot );
  case( intPSSSample ):   return( f_sample );
  case( intPSSStubborn ): return( f_stubborn );
  case( intPSSSCPSize ):  return( f_scpsize );
  case( intPSSSCPOrders ): return( f_scporders );
  case( intPSSSCPGreedy ): return( f_scpgreedy );
  case( intPSSCartStates ): return( f_cartstates );
  case( intPSSCartTrans ): return( f_carttrans );
  case( intPSSCartInit ): return( f_cartinit );
  case( intPSSDeadEnds ): return( f_deadends );
  case( intPSSLastPot ):  return( f_lastpot );
  case( intPSSUBSearch ): return( f_ubsearch );
  case( intPSSTRounds ):  return( f_troots );
  case( intPSSTState ):   return( f_tstate );
  case( intPSSDualTables ): return( f_dualtables );
  case( intPSSMaxSCP ):   return( f_maxscp );
  case( intPSSLPMemo ):   return( f_lpmemo );
  case( intPSSFrontier ): return( f_frontier );
  default: return( Solver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int PlanningSearchSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intPSSHeur ):     return( 0 );
  case( intPSSMaxPot ):   return( 32 );
  case( intPSSSample ):   return( 16 );
  case( intPSSStubborn ): return( 1 );
  case( intPSSSCPSize ):  return( 2 );
  case( intPSSSCPOrders ): return( 1 );
  case( intPSSSCPGreedy ): return( 1 );
  case( intPSSCartStates ): return( 100000 );
  case( intPSSCartTrans ): return( 1000000 );
  case( intPSSCartInit ): return( 1 );
  case( intPSSDeadEnds ): return( 1 );
  case( intPSSLastPot ):  return( 0 );
  case( intPSSUBSearch ): return( 0 );
  case( intPSSTRounds ):  return( 0 );
  case( intPSSTState ):   return( 0 );
  case( intPSSDualTables ): return( 0 );
  case( intPSSMaxSCP ):   return( 0 );
  case( intPSSLPMemo ):   return( 0 );
  case( intPSSFrontier ): return( 0 );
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
 if( name == "intPSSStubborn" )
  return( intPSSStubborn );
 if( name == "intPSSSCPSize" )
  return( intPSSSCPSize );
 if( name == "intPSSSCPOrders" )
  return( intPSSSCPOrders );
 if( name == "intPSSSCPGreedy" )
  return( intPSSSCPGreedy );
 if( name == "intPSSCartStates" )
  return( intPSSCartStates );
 if( name == "intPSSCartTrans" )
  return( intPSSCartTrans );
 if( name == "intPSSCartInit" )
  return( intPSSCartInit );
 if( name == "intPSSDeadEnds" )
  return( intPSSDeadEnds );
 if( name == "intPSSLastPot" )
  return( intPSSLastPot );
 if( name == "intPSSUBSearch" )
  return( intPSSUBSearch );
 if( name == "intPSSTRounds" )
  return( intPSSTRounds );
 if( name == "intPSSTState" )
  return( intPSSTState );
 if( name == "intPSSDualTables" )
  return( intPSSDualTables );
 if( name == "intPSSMaxSCP" )
  return( intPSSMaxSCP );
 if( name == "intPSSLPMemo" )
  return( intPSSLPMemo );
 if( name == "intPSSFrontier" )
  return( intPSSFrontier );
 return( Solver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::int_par_idx2str( idx_type idx )
 const
{
 static const std::array< std::string , 19 > names = {
  "intPSSHeur" , "intPSSMaxPot" , "intPSSSample" , "intPSSStubborn" ,
  "intPSSSCPSize" , "intPSSSCPOrders" , "intPSSSCPGreedy" ,
  "intPSSCartStates" , "intPSSCartTrans" , "intPSSCartInit" ,
  "intPSSDeadEnds" , "intPSSLastPot" , "intPSSUBSearch" , "intPSSTRounds" ,
  "intPSSTState" , "intPSSDualTables" , "intPSSMaxSCP" , "intPSSLPMemo" ,
  "intPSSFrontier" };
 if( ( idx >= intPSSHeur ) && ( idx < intLastAlgParPSS ) )
  return( names[ idx - intPSSHeur ] );
 return( Solver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

double PlanningSearchSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):     return( f_maxtime );
  case( dblPSSCartTime ): return( f_carttime );
  case( dblPSSUBTime ):   return( f_ubtime );
  case( dblPSSUBWeight ): return( f_ubweight );
  default: return( Solver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double PlanningSearchSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblPSSCartTime ): return( 0 );
  case( dblPSSUBTime ):   return( 0 );
  case( dblPSSUBWeight ): return( 2 );
  default: return( Solver::get_dflt_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PlanningSearchSolver::dbl_par_str2idx(
					    const std::string & name ) const
{
 if( name == "dblPSSCartTime" )
  return( dblPSSCartTime );
 if( name == "dblPSSUBTime" )
  return( dblPSSUBTime );
 if( name == "dblPSSUBWeight" )
  return( dblPSSUBWeight );
 return( Solver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PlanningSearchSolver::dbl_par_idx2str( idx_type idx )
 const
{
 static const std::array< std::string , 3 > names = {
  "dblPSSCartTime" , "dblPSSUBTime" , "dblPSSUBWeight" };
 if( ( idx >= dblPSSCartTime ) && ( idx < dblLastAlgParPSS ) )
  return( names[ idx - dblPSSCartTime ] );
 return( Solver::dbl_par_idx2str( idx ) );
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
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 if( ! f_pb )
  throw( std::logic_error( "PlanningSearchSolver::compute: no "
			   "PlanningBlock" ) );

 // the PlanningBlock is only read here (the heuristics work on copies of
 // it), hence it is read_lock()-ed for the whole call, unless the identity
 // of this Solver owns it already, and given back however this method is
 // left: one that cannot be locked is reported by the return value
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( kBlockLocked );

 v_plan.clear();
 v_blocked.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 f_expanded = f_evaluated = 0;
 f_bnodes = f_bclosed = f_bopen = 0;
 f_ubcost = Inf< OFValue >();
 f_ubsecs = 0;
 f_ubexpanded = f_ubevaluated = 0;
 f_trowsroot = f_trowsstate = 0;
 f_tkept = f_tlast = f_trefused = 0;
 f_memohits = 0;

 if( ( f_maxscp != 0 ) && ( ( f_maxscp < 3 ) || ( f_maxscp > 5 ) ) )
  throw( std::invalid_argument( "PlanningSearchSolver::compute: "
				"intPSSMaxSCP " + std::to_string( f_maxscp ) +
				" is not 0, 3, 4 or 5" ) );

 const auto threads =
                  unsigned( ThinComputeInterface::max_thread( f_maxthread ) );
 const PlanningSASTask task( *f_pb );

 // the cost partitionings of intPSSHeur 3 to 5, or of intPSSMaxSCP; with
 // conditional effects only the projections, no strong stubborn sets, and
 // with axioms no strong stubborn sets, and no abstraction if a condition
 // asks a derived variable
 const bool condeff = task.has_conditional_effects();
 const bool axioms = task.has_axioms();
 const bool scph = ( f_heur >= 3 ) && ( f_heur <= 5 );
 const bool maxh = ( f_maxscp > 0 ) && ( f_heur >= 0 ) && ( f_heur <= 2 );
 const int scp = scph ? f_heur : maxh ? f_maxscp : 0;
 if( condeff && ( scp == 4 ) )
  throw( std::invalid_argument( "PlanningSearchSolver::compute: the "
				"Cartesian abstractions of intPSSHeur and "
				"intPSSMaxSCP 4 are not defined on a task "
				"with conditional effects" ) );
 if( condeff && ( scp == 5 ) && f_log )
  *f_log << "PlanningSearchSolver: conditional effects, the projections "
	    "alone" << std::endl;
 if( ( scp > 0 ) && task.have_derived_conditions() )
  throw( std::invalid_argument( "PlanningSearchSolver::compute: the "
				"abstractions of intPSSHeur and intPSSMaxSCP "
				"3 to 5 are not defined on a task with "
				"conditional effects whose conditions ask "
				"derived variables" ) );
 if( condeff && f_stubborn && f_log )
  *f_log << "PlanningSearchSolver: conditional effects, no strong stubborn "
	    "sets" << std::endl;
 if( axioms && f_stubborn && f_log )
  *f_log << "PlanningSearchSolver: axioms, no strong stubborn sets"
	 << std::endl;

 const BudgetCounters bud( task , *f_pb );
 TaskHeuristic heur( f_pb , id() , f_bscfg , f_maxtime , f_heur ,
		     f_maxpot , f_lastpot != 0 , task.integer_costs() ,
		     f_tstate , f_dualtables , f_lpmemo , f_frontier != 0 );
 if( f_troots > 0 )
  heur.transport_root( f_troots );
 if( f_heur == 2 )
  heur.sample( f_sample );
 if( scp > 0 )
  heur.build_scp( task , scp == 4 ? 0 : std::max( f_scpsize , 1 ) ,
		  ( scp != 3 ) && ! condeff , f_cartinit != 0 , f_cartstates ,
		  f_carttrans ,
		  f_carttime ,
		  f_scporders , f_scpgreedy != 0 );
 // the strong stubborn sets do not see the budgets
 StubbornPruning pruning;
 const StubbornPruning * const pr =
  ( f_stubborn && ( ! condeff ) && ( ! axioms ) && ( ! bud.active() ) ) ?
  & pruning : nullptr;
 std::unique_ptr< Frontier > front;
 if( f_frontier != 0 )
  front = std::make_unique< Frontier >( task.num_operators() );
 const bool lazy = ( f_heur == 1 );
 const auto limit = f_maxiter == Inf< int >() ? std::size_t( 0 ) :
                    std::size_t( std::max( f_maxiter , 0 ) );
 const bool dead = ( f_deadends != 0 ) && ( scp > 0 );
 const UBPhase ub{ f_ubsearch , f_ubtime , f_ubweight };
 Outcome sol;
 if( ! ( task.integer_costs() && ( task.max_cost() <= kMaxIntOpCost ) ) )
  sol = search_words< double , false >( task , heur , pr , threads , lazy ,
					limit , dead , ub , bud ,
					front.get() );
 else
  if( task.max_cost() <= kMaxBucketOpCost )
   sol = search_words< std::int64_t , true >( task , heur , pr , threads ,
					      lazy , limit , dead , ub , bud ,
					      front.get() );
  else
   sol = search_words< std::int64_t , false >( task , heur , pr , threads ,
					       lazy , limit , dead , ub ,
					       bud , front.get() );
 f_expanded = sol.expanded;
 f_bnodes = sol.bytes_nodes;
 f_bclosed = sol.bytes_closed;
 f_bopen = sol.bytes_open;
 f_evaluated = heur.evaluated();
 {
  const auto t = heur.tables();
  f_tkept = t[ 0 ];
  f_tlast = t[ 1 ];
  f_trefused = t[ 2 ];
  }
 f_trowsroot = heur.transport_rows_root();
 f_trowsstate = heur.transport_rows_state();
 f_memohits = heur.memo_hits();
 f_ubcost = sol.ub_cost;
 f_ubsecs = sol.ub_secs;
 f_ubexpanded = sol.ub_expanded;
 f_ubevaluated = sol.ub_evaluated;

 if( ! sol.path.empty() ) {
  // the operators along the path: from each state, the operator of finite
  // budget whose count grows, if any, otherwise an applicable operator of
  // no budget leading to the next state, the cheapest if there are several
  for( std::size_t i = 0 ; i + 1 < sol.path.size() ; ++i ) {
   const auto & s = sol.path[ i ];
   Index best = Inf< Index >();
   bool counted = false;  // an operator of finite budget is applied
   for( std::size_t k = 0 ; k < ( sol.used.empty() ? 0 : bud.size() ) ;
	++k )
    if( sol.used[ i + 1 ][ k ] > sol.used[ i ][ k ] ) {
     counted = true;
     const Index o = task.pb_operator( bud.op( k ) );
     TaskState t = s;
     f_pb->apply_op( o , t );
     if( f_pb->applicable( o , s ) && ( t == sol.path[ i + 1 ] ) )
      best = o;
     break;
     }
   for( Index o = 0 ; ( ! counted ) && ( o < f_pb->get_NOps() ) ; ++o )
    if( ( f_pb->get_operator_budget( o ) == Inf< double >() ) &&
	f_pb->applicable( o , s ) ) {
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
  f_ub = cost;
  if( sol.solved ) {
   f_lb = cost;
   return( kOK );
   }
  }

 if( heur.stopped() )
  return( kStopTime );
 if( sol.node_limit )
  return( kStopIter );

 // the search has expanded every state within the budgets: the operators
 // blocked there, with intPSSFrontier
 if( front )
  for( std::uint32_t o = 0 ; o < task.num_operators() ; ++o )
   if( front->blocked( o ) )
    v_blocked.push_back( task.pb_operator( o ) );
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
