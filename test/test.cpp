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
 * taken away.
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
/// the value of the Objective of the AbstractBlock of the operators

double operator_cost( PlanningBlock & pb )
{
 auto obj = static_cast< FRealObjective * >(
			       pb.get_operator_Block()->get_objective() );
 obj->compute();
 return( obj->value() );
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

 // the two structures, with the plan written into their Variable
 const std::vector< std::pair< int , double > > structs = {
  { PlanningBlock::kStatic , task.f_cost } ,
  { PlanningBlock::kTimeExpanded , double( task.f_plan.size() + 1 ) } };

 for( const auto & [ st , val ] : structs ) {
  const std::string sn = name + ( st == PlanningBlock::kStatic ?
				  ", kStatic" : ", kTimeExpanded" );
  PlanningBlock p;
  load( p , task.f_file );
  SimpleConfiguration< std::pair< int , double > > sc( { st , val } );
  p.set_structure( & sc );
  p.generate_abstract_variables();
  p.generate_abstract_constraints();
  p.generate_objective();

  check( p.get_number_nested_Blocks() == p.get_NVars() + 1 ,
	 sn + ": the sub-Block" );

  p.set_plan_solution( task.f_plan );
  check( p.is_feasible( true ) , sn + ": the plan is feasible" );
  check( std::abs( operator_cost( p ) - task.f_cost ) < 1e-9 ,
	 sn + ": the value of the Objective" );

  const auto cnt = p.get_counts();
  for( Index o = 0 ; o < p.get_NOps() ; ++o )
   check( std::abs( cnt[ o ] - double( std::count( task.f_plan.begin() ,
						   task.f_plan.end() , o ) ) )
	  < 1e-9 , sn + ": the counts" );
  if( st == PlanningBlock::kTimeExpanded )
   check( p.get_plan() == task.f_plan , sn + ": the plan read back" );

  // one use less of the first operator, the flows left as they are,
  // breaks the rows linking them
  auto & x = p.get_x( task.f_plan.front() );
  x.set_value( x.get_value() - 1 );
  check( ! p.is_feasible( true ) , sn + ": one use less is infeasible" );
  }
 }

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
