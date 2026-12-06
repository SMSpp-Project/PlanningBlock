/*--------------------------------------------------------------------------*/
/*------------------------------ File test.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of PlanningBlock, with no Solver: for each task of the list
 * below it loads the file output.sas, checks a plan of the given cost and a
 * sequence that is not a plan, saves the PlanningBlock to netCDF and reads it
 * back, and then, for the structures kStatic and kTimeExpanded, writes the
 * plan into the Variable of the sub-Block [see set_plan_solution()] and
 * checks that it satisfies all the Constraint, that its cost is the value of
 * the Objective, and that it no longer does once one of its operators is
 * taken away; the same for kGroups and kStar. Then, on line.sas, it changes
 * the availability and the costs of the operators, the initial state and
 * the goal, and checks which plans are still feasible.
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

#include <cmath>

#include <filesystem>

#include <fstream>

#include <iostream>

#include <sstream>

#include "PlanningBlock.h"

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
/// the value of the Objective of the PlanningBlock and of its sub-Block,
/// which in all the structures is the cost of the operators

double operator_cost( PlanningBlock & pb )
{
 double val = 0;
 const auto add = [ & val ]( Objective * obj ) {
  if( auto r = dynamic_cast< FRealObjective * >( obj ) ) {
   r->compute();
   val += r->value();
   }
  };
 add( pb.get_objective() );
 for( Index i = 0 ; i < pb.get_number_nested_Blocks() ; ++i )
  add( pb.get_nested_Block( i )->get_objective() );
 return( val );
 }

/*--------------------------------------------------------------------------*/
/// a task, a plan of it with its cost, and a sequence that is not a plan

struct Task {
 const char * f_file;
 std::vector< Index > f_plan;
 double f_cost;
 std::vector< Index > f_wrong;
 };

/*--------------------------------------------------------------------------*/

std::string struct_name( int st )
{
 switch( st ) {
  case( PlanningBlock::kStatic ):       return( "kStatic" );
  case( PlanningBlock::kTimeExpanded ): return( "kTimeExpanded" );
  case( PlanningBlock::kGroups ):       return( "kGroups" );
  case( PlanningBlock::kStar ):         return( "kStar" );
  default:                              return( "kNoStructure" );
  }
 }

/*--------------------------------------------------------------------------*/

void load( PlanningBlock & pb , const char * file )
{
 std::ifstream in( file );
 if( ! in )
  throw( std::invalid_argument( std::string( "cannot open " ) + file ) );
 pb.load( in );
 }

/*--------------------------------------------------------------------------*/

void test_task( const Task & task )
{
 const std::string name( task.f_file );

 PlanningBlock pb;
 load( pb , task.f_file );

 double cost = -1;
 check( pb.is_plan( task.f_plan , & cost ) , name + ": the plan" );
 check( std::abs( cost - task.f_cost ) < 1e-9 , name + ": its cost" );
 check( ! pb.is_plan( task.f_wrong ) , name + ": the sequence that is "
	"not a plan" );

 // netCDF round trip
 const auto file = std::filesystem::temp_directory_path() /
                   ( name + ".nc4" );
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
  auto g = f.addGroup( "Block_0" );
  pb.serialize( g );
  }
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::read );
  PlanningBlock pb2;
  pb2.deserialize( f.getGroup( "Block_0" ) );
  bool same = ( pb2.get_NVars() == pb.get_NVars() ) &&
              ( pb2.get_NOps() == pb.get_NOps() ) &&
              ( pb2.get_Init() == pb.get_Init() ) &&
              ( pb2.get_Goal() == pb.get_Goal() );
  for( Index v = 0 ; same && ( v < pb.get_NVars() ) ; ++v )
   same = ( pb2.get_Domain( v ) == pb.get_Domain( v ) );
  for( Index o = 0 ; same && ( o < pb.get_NOps() ) ; ++o ) {
   const auto & a = pb.get_Op( o );
   const auto & b = pb2.get_Op( o );
   same = ( a.f_cost == b.f_cost ) && ( a.f_prevail == b.f_prevail ) &&
          ( a.f_effect.size() == b.f_effect.size() ) &&
          ( pb2.get_available( o ) == pb.get_available( o ) );
   for( Index e = 0 ; same && ( e < a.f_effect.size() ) ; ++e )
    same = ( a.f_effect[ e ].f_var == b.f_effect[ e ].f_var ) &&
           ( a.f_effect[ e ].f_pre == b.f_effect[ e ].f_pre ) &&
           ( a.f_effect[ e ].f_post == b.f_effect[ e ].f_post );
   }
  check( same , name + ": netCDF round trip" );
  }
 std::filesystem::remove( file );

 // the structures, with the plan written into their Variable
 const double T = task.f_plan.size() + 1;
 const std::vector< std::pair< int , double > > structs = {
  { PlanningBlock::kStatic , task.f_cost } ,
  { PlanningBlock::kTimeExpanded , T } ,
  { PlanningBlock::kGroups , task.f_cost } ,
  { PlanningBlock::kStar , T } };

 for( const auto & [ st , val ] : structs ) {
  const std::string sn = name + ", " + struct_name( st );
  const bool timed = ( st == PlanningBlock::kTimeExpanded ) ||
                     ( st == PlanningBlock::kStar );
  PlanningBlock p;
  load( p , task.f_file );
  SimpleConfiguration< std::pair< int , double > > sc( { st , val } );
  p.set_structure( & sc );
  p.generate_abstract_variables();
  p.generate_abstract_constraints();
  p.generate_objective();

  // one MCFBlock per variable, or per group, and the AbstractBlock of the
  // operators; with kStar, the master and one AbstractBlock per leaf
  const Index nsub = ( st == PlanningBlock::kStar ) ?
                     1 + p.get_NVars() - p.get_star_center().size() :
                     p.get_number_flows() + 1;
  check( p.get_number_nested_Blocks() == nsub , sn + ": the sub-Block" );
  if( ( st == PlanningBlock::kGroups ) && ( p.get_NVars() > 1 ) ) {
   bool pair = false;
   for( Index i = 0 ; i < p.get_number_flows() ; ++i )
    pair = pair || ( p.get_flow_variables( i ).size() == 2 );
   check( pair , sn + ": the groups of two variables" );
   }

  p.set_plan_solution( task.f_plan );
  check( p.is_feasible( true ) , sn + ": the plan is feasible" );
  check( std::abs( operator_cost( p ) - task.f_cost ) < 1e-9 ,
	 sn + ": the value of the Objective" );

  const auto cnt = p.get_counts();
  for( Index o = 0 ; o < p.get_NOps() ; ++o )
   check( std::abs( cnt[ o ] - double( std::count( task.f_plan.begin() ,
						   task.f_plan.end() , o ) ) )
	  < 1e-9 , sn + ": the counts" );
  if( timed )
   check( p.get_plan() == task.f_plan , sn + ": the plan read back" );

  // one use less of the first operator, the flows left as they are,
  // breaks the rows linking them
  auto & x = p.get_x( task.f_plan.front() );
  x.set_value( x.get_value() - 1 );
  check( ! p.is_feasible( true ) , sn + ": one use less is infeasible" );
  }
 }

/*--------------------------------------------------------------------------*/
/// the Modification of the task, on line.sas: from cell 0 to cell 4 by the
/// unit steps 0, 1, 2, 3 of cost 1 or by the jump 4 of cost 3

void test_modifications( void )
{
 // with no time index, the bound 4 on the optimal cost gives the jump U = 1
 const std::vector< std::pair< int , double > > structs = {
  { PlanningBlock::kStatic , 4 } , { PlanningBlock::kTimeExpanded , 4 } ,
  { PlanningBlock::kGroups , 4 } , { PlanningBlock::kStar , 4 } };

 for( const auto & [ st , val ] : structs ) {
  const bool stat = ( st == PlanningBlock::kStatic ) ||
                    ( st == PlanningBlock::kGroups );
  const std::string sn = "line.sas, " + struct_name( st ) + ": ";
  PlanningBlock p;
  load( p , "line.sas" );
  SimpleConfiguration< std::pair< int , double > > sc( { st , val } );
  p.set_structure( & sc );
  p.generate_abstract_variables();
  p.generate_abstract_constraints();
  p.generate_objective();

  const auto feasible = [ & ]( const std::vector< Index > & plan ) {
   p.set_plan_solution( plan );
   return( p.is_feasible( true ) );
   };

  // the jump disabled: its Variable fixed to 0 and its arc closed, so that
  // the flow it had is no longer feasible
  check( feasible( { 4 } ) , sn + "the jump" );
  p.close_ops( { 4 } );
  check( ( ! p.get_available( 4 ) ) && p.get_x( 4 ).is_fixed() &&
	 ( p.get_x( 4 ).get_value() == 0 ) , sn + "the jump disabled" );
  check( ! p.is_feasible( true ) , sn + "the flow of the disabled jump" );
  check( ! p.is_plan( { 4 } ) , sn + "the disabled jump is not a plan" );
  check( feasible( { 0 , 1 , 2 , 3 } ) , sn + "the steps without jump" );
  p.open_ops( { 4 } );
  check( p.get_available( 4 ) && ( ! p.get_x( 4 ).is_fixed() ) &&
	 feasible( { 4 } ) , sn + "the jump enabled again" );

  // the jump costs 5: with no time index the bound 4 makes U = 0, and the
  // jump is cut off, until it costs 3 again
  p.chg_costs( std::vector< double >{ 5 } , { 4 } );
  p.set_plan_solution( { 4 } );
  check( std::abs( operator_cost( p ) - 5 ) < 1e-9 , sn + "the new cost" );
  check( p.is_feasible( true ) != stat , sn + "the jump of cost 5" );
  p.chg_costs( std::vector< double >{ 3 } , { 4 } );
  check( feasible( { 4 } ) && ( std::abs( operator_cost( p ) - 3 ) < 1e-9 ) ,
	 sn + "the jump of cost 3 again" );

  // from cell 1: the step 0 is no longer needed
  p.chg_init( { 0 } , { 1 } );
  check( ! p.is_plan( { 0 , 1 , 2 , 3 } ) , sn + "the old plan" );
  check( feasible( { 1 , 2 , 3 } ) , sn + "the plan from cell 1" );

  // to cell 2, and then anywhere: the empty plan
  p.chg_goal( { 0 } , { 2 } );
  check( ! p.is_plan( { 1 , 2 , 3 } ) , sn + "the plan to cell 4" );
  check( feasible( { 1 } ) , sn + "the plan to cell 2" );
  p.chg_goal( { 0 } , { -1 } );
  check( p.get_Goal().empty() && feasible( {} ) ,
	 sn + "the empty plan with no goal" );
  check( feasible( { 1 , 2 } ) , sn + "any plan with no goal" );
  }
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the Block factory has the class, i.e., the library is linked in whole
 auto block = Block::new_Block( "PlanningBlock" );
 check( dynamic_cast< PlanningBlock * >( block ) , "the Block factory" );
 delete block;

 // gripper: two balls from room A to room B with one hand; line: from cell
 // 0 to cell 4 by unit steps or by a jump of cost 3 from any cell
 const std::vector< Task > tasks = {
  { "gripper.sas" , { 2 , 0 , 7 , 1 , 4 , 0 , 9 } , 7 , { 0 , 7 } } ,
  { "line.sas" , { 4 } , 3 , { 1 } } ,
  { "line.sas" , { 0 , 1 , 2 , 3 } , 4 , { 0 , 2 } } };

 for( const auto & t : tasks ) {
  try {
   test_task( t );
   }
  catch( std::exception & e ) {
   check( false , std::string( t.f_file ) + ": exception " + e.what() );
   }
  }

 try {
  test_modifications();
  }
 catch( std::exception & e ) {
  check( false , std::string( "the Modification: exception " ) + e.what() );
  }

 // a conditional effect is refused
 {
  std::istringstream in( "begin_version\n3\nend_version\nbegin_metric\n0\n"
			 "end_metric\n1\nbegin_variable\nv\n-1\n2\na\nb\n"
			 "end_variable\n0\nbegin_state\n0\nend_state\n"
			 "begin_goal\n1\n0 1\nend_goal\n1\nbegin_operator\n"
			 "o\n0\n1\n1 0 0 0 0 1\n1\nend_operator\n0\n" );
  PlanningBlock pb;
  bool thrown = false;
  try {
   pb.load( in );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "a conditional effect is refused" );
  }

 if( f_fail ) {
  std::cerr << "PlanningBlock: " << f_fail << " checks failed" << std::endl;
  return( 1 );
  }

 std::cout << "PlanningBlock: all tests passed" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
