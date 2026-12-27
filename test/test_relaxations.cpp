/*--------------------------------------------------------------------------*/
/*------------------------ File test_relaxations.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The continuous relaxations of the structures of PlanningBlock with the
 * options that keep or raise their value, on gripper.sas and line.sas, in
 * the initial state and in each state of an optimal plan, the PlanningBlock
 * being moved there by chg_init(); the values are those of the Solver of
 * LPBSCfg.txt, two HiGHSMILPSolver, the second with the separation loop of
 * intRelaxIntVars 2. The test checks that
 *
 * - the state equation with the pair rows separated until none is violated
 *   (BCfg-S-P.txt, the second Solver) has the value of kGroups over the
 *   single variables and the default groups of kGroups (BCfg-G2.txt with
 *   these groups, full G2), at most the optimal cost from the state, and
 *   that the rows separated in the states before (the first Solver) give
 *   at least the value of the state equation alone (BCfg-S.txt);
 *
 * - full G2 with its graphs shrunk by bisimulation (BCfg-G2-B.txt) has the
 *   value of full G2, with at most as many nodes;
 *
 * - the state equation and full G2 disambiguated by the h^2 mutexes
 *   (BCfg-S-D.txt, BCfg-G2-D.txt) have at least the values of the plain
 *   ones and at most the optimal cost;
 *
 * - the state equation with the visit rows and a bound on the optimal cost
 *   (BCfg-S-V.txt) has at least the value of the plain one and at most the
 *   optimal cost.
 *
 * Without HiGHSMILPSolver in the Solver factory the test is skipped.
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

#include <cmath>

#include <fstream>

#include <iostream>

#include <memory>

#include <string>

#include <vector>

#include "PlanningBlock.h"

#include "BlockSolverConfig.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

int f_fail = 0;  ///< the number of failed checks

void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  std::cerr << "FAILED: " << what << std::endl;
  ++f_fail;
  }
 }

/*--------------------------------------------------------------------------*/
/// the Configuration of the file, of type C, thrown away if it is not

template< class C >
std::unique_ptr< C > read_cfg( const std::string & file )
{
 auto c = Configuration::deserialize( file );
 auto t = dynamic_cast< C * >( c );
 if( ! t ) {
  delete c;
  throw( std::invalid_argument( file + " is not of the type expected" ) );
  }
 return( std::unique_ptr< C >( t ) );
 }

/*--------------------------------------------------------------------------*/
/// a PlanningBlock of the task, with the BlockConfig of the file and the
/// Solver of LPBSCfg.txt, optionally with other groups of kGroups

struct Relax {
 PlanningBlock f_pb;

 Relax( const char * task , const std::string & bcfg ,
	std::vector< std::vector< Index > > groups = {} ) {
  std::ifstream in( task );
  if( ! in )
   throw( std::invalid_argument( std::string( "cannot open " ) + task ) );
  f_pb.load( in );
  read_cfg< BlockConfig >( bcfg )->apply( & f_pb );
  if( ! groups.empty() )
   f_pb.set_variable_groups( std::move( groups ) );
  f_pb.generate_abstract_variables();
  f_pb.generate_abstract_constraints();
  f_pb.generate_objective();
  read_cfg< BlockSolverConfig >( "LPBSCfg.txt" )->apply( & f_pb );
  }

 ~Relax() { f_pb.unregister_Solvers( true ); }

 /// the value of the k-th Solver, +infinity if it ends with no solution
 double value( Index k ) {
  auto it = f_pb.get_registered_solvers().begin();
  std::advance( it , k );
  const int status = ( *it )->compute();
  if( ( status != Solver::kOK ) && ( status != Solver::kLowPrecision ) )
   return( Inf< double >() );
  return( ( *it )->get_lb() );
  }

 /// moves the initial state to s
 void move( const std::vector< Index > & s ) {
  std::vector< int > x( s.begin() , s.end() );
  f_pb.chg_init( x , Block::Range( 0 , x.size() ) );
  }

 /// the number of nodes of the graphs that are states
 Index nodes( void ) const {
  Index n = 0;
  for( Index i = 0 ; i < f_pb.get_number_flows() ; ++i )
   n += f_pb.get_state_nodes( i );
  return( n );
  }
 };

/*--------------------------------------------------------------------------*/
/// the checks of the file comments on task, whose optimal plan is plan

void test_task( const char * task , const std::vector< Index > & plan )
{
 const std::string sn = std::string( task ) + ", relaxations: ";
 static constexpr double eps = 1e-6;

 // the states along the plan, and the cost from each of them
 PlanningBlock p;
 {
  std::ifstream in( task );
  p.load( in );
  }
 std::vector< std::vector< Index > > states = { p.get_Init() };
 for( auto o : plan ) {
  auto s = states.back();
  p.apply_op( o , s );
  states.push_back( std::move( s ) );
  }
 std::vector< double > togo( plan.size() + 1 , 0 );
 for( Index t = plan.size() ; t-- > 0 ; )
  togo[ t ] = togo[ t + 1 ] + p.get_Op( plan[ t ] ).f_cost;

 // the groups of full G2: the single variables and the default groups of
 // kGroups, which are the candidates of the pair rows; the structures
 // compared with full G2 have the same groups
 std::vector< std::vector< Index > > full;
 {
  Relax g( task , "BCfg-G2.txt" );
  for( Index v = 0 ; v < g.f_pb.get_NVars() ; ++v )
   full.push_back( { v } );
  for( Index i = 0 ; i < g.f_pb.get_number_flows() ; ++i )
   if( g.f_pb.get_flow_variables( i ).size() > 1 )
    full.push_back( g.f_pb.get_flow_variables( i ) );
  }

 Relax s( task , "BCfg-S.txt" );
 Relax sp( task , "BCfg-S-P.txt" );
 Relax sd( task , "BCfg-S-D.txt" );
 Relax sv( task , "BCfg-S-V.txt" );
 Relax g2( task , "BCfg-G2.txt" , full );
 Relax g2b( task , "BCfg-G2-B.txt" , full );
 Relax g2d( task , "BCfg-G2-D.txt" , full );

 check( g2b.nodes() <= g2.nodes() , sn + "the shrunk graphs are smaller" );

 for( Index t = 0 ; t < states.size() ; ++t ) {
  const std::string st = sn + "state " + std::to_string( t ) + ", ";
  if( t > 0 )
   for( auto r : { & s , & sp , & sd , & sv , & g2 , & g2b , & g2d } )
    r->move( states[ t ] );

  const double hs = s.value( 0 );
  const double hsep0 = sp.value( 0 );  // the rows separated so far
  const double hsep = sp.value( 1 );   // separated until none is violated
  const double hg2 = g2.value( 0 );
  check( std::abs( hsep - hg2 ) <= eps , st + "the separated pair rows "
	 "give " + std::to_string( hsep ) + ", full G2 " +
	 std::to_string( hg2 ) );
  check( ( hsep0 >= hs - eps ) && ( hsep0 <= hsep + eps ) &&
	 ( hsep <= togo[ t ] + eps ) , st + "the rows of the states before" );

  const double hg2b = g2b.value( 0 );
  check( std::abs( hg2b - hg2 ) <= eps , st + "kGroups shrunk gives " +
	 std::to_string( hg2b ) + ", unshrunk " + std::to_string( hg2 ) );

  const double hsd = sd.value( 0 );
  const double hg2d = g2d.value( 0 );
  check( ( hsd >= hs - eps ) && ( hsd <= togo[ t ] + eps ) ,
	 st + "the disambiguated state equation gives " +
	 std::to_string( hsd ) + ", plain " + std::to_string( hs ) );
  check( ( hg2d >= hg2 - eps ) && ( hg2d <= togo[ t ] + eps ) ,
	 st + "the disambiguated kGroups gives " + std::to_string( hg2d ) +
	 ", plain " + std::to_string( hg2 ) );

  const double hsv = sv.value( 0 );
  check( ( hsv >= hs - eps ) && ( hsv <= togo[ t ] + eps ) ,
	 st + "the state equation with the visit rows gives " +
	 std::to_string( hsv ) + ", plain " + std::to_string( hs ) );
  }

 check( sp.f_pb.get_pair_rows().size() ==
	sp.f_pb.get_pair_groups().size() , sn + "the groups of the rows" );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/// the test of the file comments: the number of failed checks

int test_relaxations( void )
{
 if( ! Solver::has_Solver( "HiGHSMILPSolver" ) ) {
  std::cout << "PlanningBlock: no HiGHSMILPSolver, the relaxations are not "
            << "tested" << std::endl;
  return( 0 );
  }

 // the optimal plans of the unit test [see test.cpp]
 try {
  test_task( "gripper.sas" , { 2 , 0 , 7 , 1 , 4 , 0 , 9 } );
  test_task( "line.sas" , { 4 } );
  }
 catch( std::exception & e ) {
  check( false , std::string( "the relaxations: exception " ) + e.what() );
  }
 return( f_fail );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File test_relaxations.cpp --------------------*/
/*--------------------------------------------------------------------------*/
