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
 * the goal, and checks which plans are still feasible; on gripper.sas, it
 * calls the setters and the getters by their names in the methods
 * factory, applies a PlanningBlockChange and its undo and reads it back
 * from netCDF, and maps a solution and some Modification between the
 * PlanningBlock and its copy. Last, a depth-first branch-and-bound written
 * here drives a PlanningRelaxationSolver with no inner Solver on both
 * tasks, with and without the table of the states, and finds the optimal
 * plans, the PlanningBlock back at its initial state at the end. The task
 * written by write_sas() is read back the same; given the driver of Fast
 * Downward as its first argument (and, as the second, the interpreter
 * that runs it), the test also runs FastDownwardSolver on both tasks, also
 * after a change of the initial state, and checks its plans.
 * PlanningSearchSolver, with no inner Solver (a uniform-cost search), finds
 * the optimal plans of both tasks by A* and by HDA* on two workers, with
 * the strong stubborn sets and without, and so it does with the saturated
 * cost partitioning over projections as the heuristic, with one order and
 * with four.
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

#include <functional>

#include <iostream>

#include <numeric>

#include <set>

#include <sstream>

#include "PlanningBlock.h"

#include "FastDownwardSolver.h"

#include "PlanningRelaxationSolver.h"

#include "PlanningSASTask.h"

#include "PlanningSearchSolver.h"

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

 // the groups and the center given, saved and read back with the task
 if( pb.get_NVars() > 1 ) {
  PlanningBlock pg;
  load( pg , task.f_file );
  pg.set_variable_groups( { { 0 , 1 } } );
  pg.set_star_center( { 1 } );
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
   auto g = f.addGroup( "Block_0" );
   pg.serialize( g );
   }
  netCDF::NcFile f( file.string() , netCDF::NcFile::read );
  PlanningBlock pr , ps;
  pr.deserialize( f.getGroup( "Block_0" ) );
  ps.deserialize( f.getGroup( "Block_0" ) );
  using SC = SimpleConfiguration< std::pair< int , double > >;
  SC grp( { PlanningBlock::kGroups , 0 } );
  SC str( { PlanningBlock::kStar , 3 } );
  pr.set_structure( & grp );
  ps.set_structure( & str );
  check( ( pr.get_number_flows() == 1 ) &&
	 ( pr.get_flow_variables( 0 ) == std::vector< Index >{ 0 , 1 } ) &&
	 ( ps.get_star_center() == std::vector< Index >{ 1 } ) ,
	 name + ": the groups and the center in netCDF" );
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

  // the structure in netCDF: a PlanningBlock read back builds the same
  {
   const auto sf = std::filesystem::temp_directory_path() / "pbstr.nc4";
   {
    netCDF::NcFile f( sf.string() , netCDF::NcFile::replace );
    auto g = f.addGroup( "Block_0" );
    p.serialize( g );
    }
   {
    netCDF::NcFile f( sf.string() , netCDF::NcFile::read );
    PlanningBlock back;
    back.deserialize( f.getGroup( "Block_0" ) );
    check( ( back.get_structure_type() == st ) &&
	   ( back.get_number_nested_Blocks() == nsub ) ,
	   sn + ": the structure in netCDF" );
    }
   std::filesystem::remove( sf );
   }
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
  p.close_ops( Block::Range( 4 , 5 ) );
  check( ( ! p.get_available( 4 ) ) && p.get_x( 4 ).is_fixed() &&
	 ( p.get_x( 4 ).get_value() == 0 ) , sn + "the jump disabled" );
  check( ! p.is_feasible( true ) , sn + "the flow of the disabled jump" );
  check( ! p.is_plan( { 4 } ) , sn + "the disabled jump is not a plan" );
  check( feasible( { 0 , 1 , 2 , 3 } ) , sn + "the steps without jump" );
  p.open_ops( Block::Subset{ 4 } );
  check( p.get_available( 4 ) && ( ! p.get_x( 4 ).is_fixed() ) &&
	 feasible( { 4 } ) , sn + "the jump enabled again" );

  // the jump costs 5: with no time index the bound 4 makes U = 0, and the
  // jump is cut off, until it costs 3 again
  p.chg_costs( std::vector< double >{ 5 } , Block::Subset{ 4 } );
  p.set_plan_solution( { 4 } );
  check( std::abs( operator_cost( p ) - 5 ) < 1e-9 , sn + "the new cost" );
  check( p.is_feasible( true ) != stat , sn + "the jump of cost 5" );
  p.chg_costs( std::vector< double >{ 3 } , Block::Range( 4 , 5 ) );
  check( feasible( { 4 } ) && ( std::abs( operator_cost( p ) - 3 ) < 1e-9 ) ,
	 sn + "the jump of cost 3 again" );

  // from cell 1: the step 0 is no longer needed
  p.chg_init( std::vector< int >{ 1 } , Block::Subset{ 0 } );
  check( ! p.is_plan( { 0 , 1 , 2 , 3 } ) , sn + "the old plan" );
  check( feasible( { 1 , 2 , 3 } ) , sn + "the plan from cell 1" );

  // to cell 2, and then anywhere: the empty plan
  p.chg_goal( std::vector< int >{ 2 } , Block::Range( 0 , 1 ) );
  check( ! p.is_plan( { 1 , 2 , 3 } ) , sn + "the plan to cell 4" );
  check( feasible( { 1 } ) , sn + "the plan to cell 2" );
  p.chg_goal( std::vector< int >{ -1 } , Block::Subset{ 0 } );
  check( p.get_Goal().empty() && feasible( {} ) ,
	 sn + "the empty plan with no goal" );
  check( feasible( { 1 , 2 } ) , sn + "any plan with no goal" );
  }
 }

/*--------------------------------------------------------------------------*/
/// the methods factory, PlanningBlockChange and the copy, on gripper.sas

void test_infrastructure( void )
{
 using PBM = PlanningBlockMod;
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };

 PlanningBlock p;
 load( p , "gripper.sas" );

 // the setters and the getters by their names in the methods factory
 auto chg = Block::get_method< Block::FunctionType< Block::MF_dbl_sp ,
						    Block::Range > >(
						  "PlanningBlock::chg_costs" );
 auto get = Block::get_method< Block::QueryType< Block::MF_dbl_msp ,
						 Block::Range > >(
						  "PlanningBlock::get_costs" );
 auto cls = Block::get_method< Block::FunctionType< Block::Subset && ,
						    bool > >(
						  "PlanningBlock::close_ops" );
 auto avl = Block::get_method< Block::QueryType< Block::MF_int_msp ,
						 Block::c_Subset & , bool > >(
					      "PlanningBlock::get_available" );
 check( chg && get && cls && avl , "the methods factory" );
 if( chg && get && cls && avl ) {
  ( *chg )( & p , std::vector< double >{ 2 , 3 } , Block::Range( 0 , 2 ) ,
	    eNoBlck , eNoBlck );
  std::vector< double > c( 2 );
  ( *get )( & p , c , Block::Range( 0 , 2 ) );
  check( ( c[ 0 ] == 2 ) && ( c[ 1 ] == 3 ) , "chg_costs by its name" );
  ( *cls )( & p , Block::Subset{ 5 } , false , eNoBlck , eNoBlck );
  std::vector< int > a( 2 );
  ( *avl )( & p , a , Block::Subset{ 5 , 6 } , false );
  check( ( a[ 0 ] == 0 ) && ( a[ 1 ] == 1 ) , "close_ops by its name" );
  auto chv = Block::get_method< Block::FunctionType< Block::MF_int_sp ,
						     Block::Range > >(
					      "PlanningBlock::chg_available" );
  check( chv , "chg_available in the methods factory" );
  if( chv ) {
   ( *chv )( & p , std::vector< int >{ 1 , 0 } , Block::Range( 5 , 7 ) ,
	     eNoBlck , eNoBlck );
   ( *avl )( & p , a , Block::Subset{ 5 , 6 } , false );
   check( ( a[ 0 ] == 1 ) && ( a[ 1 ] == 0 ) , "chg_available by its name" );
   p.chg_available( std::vector< int >{ 1 } , Block::Subset{ 6 } );
   }
  p.chg_costs( std::vector< double >{ 1 , 1 } , Block::Range( 0 , 2 ) );
  p.open_ops( Block::Range( 5 , 6 ) );
  }

 // a PlanningBlockChange of the goal, its undo, and its netCDF round trip
 {
  const auto g = p.get_Goal().front();
  const int other = ( g.second + 1 ) % p.get_Domain( g.first );
  PlanningBlockChange pc( PBM::eChgGoal , { g.first } ,
			  { double( other ) } );
  auto undo = pc.apply( & p , true );
  std::vector< int > now( 1 );
  p.get_goal( now , Block::Range( g.first , g.first + 1 ) );
  check( now[ 0 ] == other , "PlanningBlockChange of the goal" );
  undo->apply( & p );
  p.get_goal( now , Block::Range( g.first , g.first + 1 ) );
  check( now[ 0 ] == int( g.second ) , "its undo" );
  delete undo;

  const auto file = std::filesystem::temp_directory_path() / "pbchg.nc4";
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
   auto gr = f.addGroup( "Change_0" );
   pc.serialize( gr );
   }
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::read );
   auto rc = Change::new_Change( "PlanningBlockChange" );
   rc->deserialize( f.getGroup( "Change_0" ) );
   auto r = dynamic_cast< PlanningBlockChange * >( rc );
   check( r && ( r->type() == pc.type() ) && ( r->nms() == pc.nms() ) &&
	  ( r->values() == pc.values() ) ,
	  "PlanningBlockChange netCDF round trip" );
   delete rc;
   }
  std::filesystem::remove( file );

  // disabling an operator, undone by enabling it
  PlanningBlockChange off( PBM::eCloseOps , { 3 } );
  auto on = off.apply( & p , true );
  check( ! p.get_available( 3 ) , "PlanningBlockChange of the operators" );
  on->apply( & p );
  check( p.get_available( 3 ) , "its undo, enabling the operator" );
  delete on;
  }

 // the copy: the same structure, the solution mapped back, and the
 // Modification of the original mapped forward
 SimpleConfiguration< std::pair< int , double > > sc(
				     { PlanningBlock::kTimeExpanded , 8 } );
 p.set_structure( & sc );
 p.generate_abstract_variables();
 p.generate_abstract_constraints();
 p.generate_objective();

 auto cp = static_cast< PlanningBlock * >( p.get_R3_Block() );
 cp->generate_abstract_variables();
 cp->generate_abstract_constraints();
 cp->generate_objective();
 check( cp->get_number_nested_Blocks() == p.get_number_nested_Blocks() ,
	"the copy has the same sub-Block" );

 cp->set_plan_solution( plan );
 p.map_back_solution( cp );
 check( ( p.get_plan() == plan ) && p.is_feasible( true ) ,
	"the solution of the copy mapped back" );

 // the Solution of the whole tree, read and written back
 {
  auto sol = p.get_Solution( nullptr , false );
  p.get_x( plan[ 0 ] , 0 ).set_value( 0 );
  sol->write( & p );
  check( p.get_plan() == plan , "the Solution written back" );
  delete sol;
  }

 p.close_ops( Block::Subset{ 9 } , false , eNoMod , eNoMod );
 const auto close = std::make_shared< PlanningBlockSbstMod >( & p ,
					PBM::eCloseOps , Block::Subset{ 9 } );
 p.chg_costs( std::vector< double >{ 4 } , Block::Range( 2 , 3 ) , eNoMod ,
	      eNoMod );
 const auto cost = std::make_shared< PlanningBlockRngdMod >( & p ,
				     PBM::eChgCost , Block::Range( 2 , 3 ) );
 check( p.map_forward_Modification( cp , close.get() ) &&
	p.map_forward_Modification( cp , cost.get() ) ,
	"the Modification mapped forward" );
 check( ( ! cp->get_available( 9 ) ) && cp->get_x( 9 , 0 ).is_fixed() &&
	( cp->get_Op( 2 ).f_cost == 4 ) , "the copy changed with them" );
 delete cp;
 }

/*--------------------------------------------------------------------------*/
/// the design Variable, on gripper.sas, with a design cost of 1 for each
/// operator: the optimal plan uses 6 distinct operators, at a total of 13

void test_design( void )
{
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };
 using SC = SimpleConfiguration< std::pair< int , double > >;

 const std::vector< std::pair< int , double > > structs = {
  { PlanningBlock::kStatic , 7 } , { PlanningBlock::kTimeExpanded , 8 } };
 for( const auto & [ st , val ] : structs ) {
  const std::string sn = "gripper.sas, design, " + struct_name( st ) + ": ";
  PlanningBlock p;
  load( p , "gripper.sas" );
  p.set_design_costs( std::vector< double >( p.get_NOps() , 1 ) );
  SC sc( { st , val } );
  p.set_structure( & sc );
  p.generate_abstract_variables();
  p.generate_abstract_constraints();
  p.generate_objective();

  p.set_plan_solution( plan );
  check( p.is_feasible( true ) , sn + "the plan with its operators built" );
  check( std::abs( operator_cost( p ) - 13 ) < 1e-9 , sn + "its cost" );
  p.get_z( plan[ 0 ] ).set_value( 0 );
  check( ! p.is_feasible( true ) , sn + "an operator used and not built" );
  p.get_z( plan[ 0 ] ).set_value( 1 );

  auto chg = Block::get_method< Block::FunctionType< Block::MF_dbl_sp ,
						     Block::Range > >(
					  "PlanningBlock::chg_design_costs" );
  check( chg , sn + "chg_design_costs in the methods factory" );
  if( chg ) {
   ( *chg )( & p , std::vector< double >{ 5 } ,
	     Block::Range( plan[ 0 ] , plan[ 0 ] + 1 ) , eNoBlck , eNoBlck );
   check( std::abs( operator_cost( p ) - 17 ) < 1e-9 ,
	  sn + "the new design cost" );
   }
  }

 // the design costs in netCDF, and kStar, which has no design Variable
 PlanningBlock p;
 load( p , "gripper.sas" );
 std::vector< double > dc( p.get_NOps() );
 std::iota( dc.begin() , dc.end() , 1 );
 p.set_design_costs( std::vector< double >( dc ) );
 const auto file = std::filesystem::temp_directory_path() / "pbdes.nc4";
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
  auto g = f.addGroup( "Block_0" );
  p.serialize( g );
  }
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::read );
  PlanningBlock r;
  r.deserialize( f.getGroup( "Block_0" ) );
  check( r.get_design_costs() == dc , "the design costs in netCDF" );
  }
 std::filesystem::remove( file );

 // with the static Variable configured to 2, the operators are continuous
 // and the design Variable binary
 {
  PlanningBlock q;
  load( q , "gripper.sas" );
  q.set_design_costs( std::vector< double >( q.get_NOps() , 1 ) );
  SC sc( { PlanningBlock::kStatic , 7 } );
  q.set_structure( & sc );
  SimpleConfiguration< int > two( 2 );
  q.generate_abstract_variables( & two );
  check( ( q.get_x( 0 ).get_type() == ColVariable::kNonNegative ) &&
	 ( q.get_z( 0 ).get_type() == ColVariable::kBinary ) ,
	 "the operators relaxed, the design binary" );
  }

 bool thrown = false;
 try {
  SC sc( { PlanningBlock::kStar , 8 } );
  p.set_structure( & sc );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "kStar refuses the design Variable" );
 }

/*--------------------------------------------------------------------------*/
/// the future cost of a stage, on gripper.sas over 8 steps

void test_future_cost( void )
{
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };
 PlanningBlock p;
 load( p , "gripper.sas" );
 p.set_future_cost();
 SimpleConfiguration< std::pair< int , double > > sc(
				     { PlanningBlock::kTimeExpanded , 8 } );
 p.set_structure( & sc );
 p.generate_abstract_variables();
 p.generate_abstract_constraints();
 p.generate_objective();

 const std::string sn = "gripper.sas, future cost: ";
 const auto pfb = p.get_future_cost_Block();
 check( ( p.get_number_nested_Blocks() == p.get_NVars() + 2 ) && pfb &&
	( pfb->get_PolyhedralFunction().get_num_active_var() ==
	  p.get_state_size() ) ,
	sn + "the PolyhedralFunctionBlock of the final state" );

 // the final state of the plan, one-hot, and the rows of the initial one
 p.set_plan_solution( plan );
 check( p.is_feasible( true ) , sn + "the plan" );
 std::vector< Index > s = p.get_Init();
 for( auto o : plan )
  for( const auto & e : p.get_Op( o ).f_effect )
   s[ e.f_var ] = e.f_post;
 bool onehot = true , rows = true;
 for( Index v = 0 ; v < p.get_NVars() ; ++v )
  for( Index d = 0 ; d < p.get_Domain( v ) ; ++d ) {
   onehot = onehot && ( p.get_end_state_var( v , d )->get_value() ==
			( d == s[ v ] ? 1 : 0 ) );
   const auto r = p.get_state_row( v , d );
   rows = rows && ( r->get_lhs() == r->get_rhs() ) &&
          ( r->get_rhs() == ( d == p.get_Init()[ v ] ? -1 : 0 ) );
   }
 check( onehot , sn + "the final state one-hot" );
 check( rows , sn + "the rows of the initial state" );

 // saved and read back
 const auto file = std::filesystem::temp_directory_path() / "pbfc.nc4";
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
  auto g = f.addGroup( "Block_0" );
  p.serialize( g );
  }
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::read );
  PlanningBlock r;
  r.deserialize( f.getGroup( "Block_0" ) );
  check( r.has_future_cost() &&
	 ( r.get_number_nested_Blocks() == p.get_NVars() + 2 ) ,
	 sn + "in netCDF" );
  }
 std::filesystem::remove( file );
 }

/*--------------------------------------------------------------------------*/
/// the copy of the state of a stage, on gripper.sas over 8 steps

void test_state_copy( void )
{
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };
 PlanningBlock p;
 load( p , "gripper.sas" );
 p.set_future_cost();
 p.set_state_copy();
 SimpleConfiguration< std::pair< int , double > > sc(
				     { PlanningBlock::kTimeExpanded , 8 } );
 p.set_structure( & sc );
 p.generate_abstract_variables();
 p.generate_abstract_constraints();
 p.generate_objective();

 const std::string sn = "gripper.sas, copy of the state: ";
 const auto in = p.get_stage_Block();
 check( ( p.get_number_nested_Blocks() == 1 ) && in &&
	( in->get_number_nested_Blocks() == p.get_NVars() + 2 ) &&
	( p.get_future_cost_Block() == in->get_future_cost_Block() ) ,
	sn + "the PlanningBlock of the stage" );

 // the rows of the copy, whose sides are the initial state, and the plan
 Index n = 0;
 bool rows = true;
 for( Index v = 0 ; v < p.get_NVars() ; ++v )
  for( Index d = 0 ; d + 1 < p.get_Domain( v ) ; ++d , ++n ) {
   const auto r = p.get_state_row( v , d );
   const auto & f = static_cast< LinearFunction & >( *r->get_function() );
   rows = rows && ( f.get_num_active_var() == 1 ) &&
	  ( f.get_active_var( 0 ) == p.get_source_var( v , d ) );
   r->set_both( d == p.get_Init()[ v ] ? 1 : 0 );
   }
 check( rows && ( n == p.get_state_size() - p.get_NVars() ) &&
	( ! p.get_state_row( 0 , p.get_Domain( 0 ) - 1 ) ) &&
	( p.get_number_static_constraints() == 1 ) , sn + "the rows" );
 p.set_plan_solution( plan );
 check( p.is_feasible( true ) , sn + "the plan" );

 // a change of the costs goes to the stage
 const std::vector< double > c = { 5 };
 p.chg_costs( c , Block::Range( 3 , 4 ) );
 check( in->get_Op( 3 ).f_cost == 5 , sn + "a change of the costs" );

 // saved and read back
 const auto file = std::filesystem::temp_directory_path() / "pbsc.nc4";
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
  auto g = f.addGroup( "Block_0" );
  p.serialize( g );
  }
 {
  netCDF::NcFile f( file.string() , netCDF::NcFile::read );
  PlanningBlock r;
  r.deserialize( f.getGroup( "Block_0" ) );
  check( r.has_state_copy() && r.get_stage_Block() &&
	 ( r.get_stage_Block()->get_Op( 3 ).f_cost == 5 ) , sn + "in netCDF" );
  }
 std::filesystem::remove( file );
 }

/*--------------------------------------------------------------------------*/
/// the systematic groups and the labels, on gripper.sas

void test_groups_labels( void )
{
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };
 const std::string sn = "gripper.sas, groups and labels: ";

 // the interesting patterns: distinct, sorted, of at most k variables, the
 // goal variables alone among them
 PlanningBlock p;
 load( p , "gripper.sas" );
 for( Index k = 1 ; k <= 3 ; ++k ) {
  const auto sg = p.systematic_groups( k );
  std::set< std::vector< Index > > seen;
  bool ok = ! sg.empty();
  for( const auto & g : sg )
   ok = ok && ( g.size() <= k ) && std::is_sorted( g.begin() , g.end() ) &&
	seen.insert( g ).second;
  for( const auto & [ v , d ] : p.get_Goal() )
   ok = ok && seen.count( { v } );
  check( ok , sn + "the interesting patterns of size " + std::to_string( k ) );
  }

 // the same plan feasible with and without the labels, with fewer arcs and
 // rows with them, for kStatic and for the systematic groups of size 2
 for( int st : { int( PlanningBlock::kStatic ) ,
		 int( PlanningBlock::kGroups ) } ) {
  Index arcs[ 2 ] , rows[ 2 ];
  for( int lc = 0 ; lc < 2 ; ++lc ) {
   PlanningBlock q;
   load( q , "gripper.sas" );
   q.set_systematic_groups( 2 );
   q.set_label_combination( lc );
   SimpleConfiguration< int > sc( st );
   q.set_structure( & sc );
   q.generate_abstract_variables();
   q.generate_abstract_constraints();
   q.generate_objective();
   arcs[ lc ] = 0;
   for( Index i = 0 ; i < q.get_number_flows() ; ++i )
    arcs[ lc ] += q.get_flow( i )->get_NArcs();
   rows[ lc ] = 0;
   q.for_each_constraint_group( [ & ]( const BaseGroup & g ) {
     g.for_each_as< FRowConstraint >( [ & ]( FRowConstraint & ) {
       ++rows[ lc ]; } ); } );
   q.set_plan_solution( plan );
   check( q.is_feasible( true ) , sn + "the plan, structure " +
	  std::to_string( st ) + ( lc ? " with" : " without" ) + " labels" );
   }
  check( ( arcs[ 1 ] < arcs[ 0 ] ) && ( rows[ 1 ] < rows[ 0 ] ) ,
	 sn + "fewer arcs and rows with the labels, structure " +
	 std::to_string( st ) );
  }
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the depth-first branch-and-bound of the PlanningRelaxationSolver on the
/// prefixes of the plans of a task, with h = 0: the cost of the plan found,
/// which must be the optimum, and the plan itself

void test_relaxation( const char * file , double opt , bool transp )
{
 const std::string sn = std::string( file ) + ", PlanningRelaxationSolver" +
                        ( transp ? " with the table: " : ": " );
 PlanningBlock p;
 load( p , file );
 const auto init = p.get_Init();
 auto s = dynamic_cast< PlanningRelaxationSolver * >(
		       Solver::new_Solver( "PlanningRelaxationSolver" ) );
 check( s , sn + "the Solver factory" );
 p.register_Solver( s );
 s->set_par( PlanningRelaxationSolver::intPRSTransp , transp ? 1 : 0 );

 // without the table the prefixes may cycle: they are cut at 12 steps
 double best = Inf< double >();
 std::vector< Block::Index > plan;
 std::function< void( int ) > dfs = [ & ]( int depth ) {
  if( s->compute() == Solver::kInfeasible )
   return;
  if( s->get_lb() >= best )
   return;
  if( s->get_true_ub() < Inf< double >() ) {
   best = s->get_true_ub();
   plan = s->prefix();
   return;
   }
  if( depth >= 12 )
   return;
  for( auto c : s->branch() ) {
   auto u = s->apply( c , true );
   dfs( depth + 1 );
   s->apply( u );
   delete u;
   delete c;
   }
  };
 dfs( 0 );

 check( std::abs( best - opt ) < 1e-9 , sn + "the optimal cost" );
 check( p.get_Init() == init , sn + "the initial state back" );
 double cost;
 check( p.is_plan( plan , & cost ) && ( std::abs( cost - opt ) < 1e-9 ) ,
	sn + "the plan" );
 check( s->prefix().empty() && ( s->prefix_cost() == 0 ) ,
	sn + "the prefix back to empty" );
 p.unregister_Solvers( true );

 // a PlanningStepChange and its netCDF round trip
 PlanningStepChange pc( 2 , false , { 0 } , { 1 } );
 const auto f = std::filesystem::temp_directory_path() / "pbstep.nc4";
 {
  netCDF::NcFile nf( f.string() , netCDF::NcFile::replace );
  auto gr = nf.addGroup( "Change_0" );
  pc.serialize( gr );
  }
 {
  netCDF::NcFile nf( f.string() , netCDF::NcFile::read );
  auto rc = Change::new_Change( "PlanningStepChange" );
  rc->deserialize( nf.getGroup( "Change_0" ) );
  auto r = dynamic_cast< PlanningStepChange * >( rc );
  check( r && ( r->op() == 2 ) && ( ! r->forward() ) &&
	 ( r->nms() == pc.nms() ) && ( r->values() == pc.values() ) ,
	 sn + "PlanningStepChange netCDF round trip" );
  delete rc;
  }
 std::filesystem::remove( f );
 }

/// write_sas() read back by load(), and, with the driver of Fast Downward
/// (and the interpreter that runs it, if given), the plans of
/// FastDownwardSolver

void test_fast_downward( const char * file , double opt ,
			 const std::string & driver ,
			 const std::string & python )
{
 const std::string sn = std::string( file ) + ", FastDownwardSolver: ";
 PlanningBlock p;
 load( p , file );

 std::ostringstream os;
 p.write_sas( os );
 PlanningBlock q;
 std::istringstream is( os.str() );
 q.load( is );
 bool same = ( p.get_NVars() == q.get_NVars() ) &&
             ( p.get_NOps() == q.get_NOps() ) &&
             ( p.get_Init() == q.get_Init() ) &&
             ( p.get_Goal() == q.get_Goal() );
 for( Block::Index o = 0 ; same && ( o < p.get_NOps() ) ; ++o ) {
  const auto & a = p.get_Op( o );
  const auto & b = q.get_Op( o );
  same = ( a.f_cost == b.f_cost ) && ( a.f_prevail == b.f_prevail ) &&
         ( b.f_name == "o" + std::to_string( o ) );
  for( Block::Index k = 0 ; same && ( k < a.f_effect.size() ) ; ++k )
   same = ( a.f_effect[ k ].f_var == b.f_effect[ k ].f_var ) &&
          ( a.f_effect[ k ].f_pre == b.f_effect[ k ].f_pre ) &&
          ( a.f_effect[ k ].f_post == b.f_effect[ k ].f_post );
  }
 check( same , sn + "write_sas() read back" );

 if( driver.empty() )
  return;

 auto s = dynamic_cast< FastDownwardSolver * >(
		    Solver::new_Solver( "FastDownwardSolver" ) );
 check( s , sn + "the Solver factory" );
 p.register_Solver( s );
 s->set_par( FastDownwardSolver::strFDDriver , std::string( driver ) );
 if( ! python.empty() )
  s->set_par( FastDownwardSolver::strFDPython , std::string( python ) );
 s->set_par( Solver::dblMaxTime , 60.0 );
 double cost;
 const bool optimal = ( s->compute() == Solver::kOK ) &&
		      ( std::abs( s->get_ub() - opt ) < 1e-9 ) &&
		      ( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
		      p.is_plan( s->get_plan() , & cost ) &&
		      ( std::abs( cost - opt ) < 1e-9 );
 check( optimal , sn + "the optimal plan" );
 if( ! optimal ) {  // the command and the output of the planner, to see why
  s->set_par( Solver::intLogVerb , 1 );
  s->set_log( & std::cout );
  s->compute();
  s->set_log( nullptr );
  s->set_par( Solver::intLogVerb , 0 );
  }

 // from the state the first operator of the plan reaches, the rest of it
 // costs the rest
 const auto plan = s->get_plan();
 if( ! plan.empty() ) {
  auto x = p.get_Init();
  for( const auto & e : p.get_Op( plan[ 0 ] ).f_effect )
   x[ e.f_var ] = e.f_post;
  const std::vector< int > xi( x.begin() , x.end() );
  p.chg_init( xi , Block::Range( 0 , xi.size() ) );
  const double rest = opt - p.get_Op( plan[ 0 ] ).f_cost;
  check( ( s->compute() == Solver::kOK ) &&
	 ( std::abs( s->get_ub() - rest ) < 1e-9 ) ,
	 sn + "the plan after a change of the initial state" );
  }
 p.unregister_Solvers( true );
 }

/// the fact landmarks: in every task each fact of the goal is one, and in
/// line.sas the only one is the cell 4, which the jump reaches from any cell

void test_landmarks( const char * file )
{
 const std::string sn = std::string( file ) + ", PlanningFactLandmarks: ";
 PlanningBlock p;
 load( p , file );
 const PlanningSASTask task( p );
 const PlanningFactLandmarks lm( task );
 check( lm.solvable() , sn + "the goal is reached" );
 const auto & l = lm.landmarks();
 task.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t d ) {
  check( std::any_of( l.begin() , l.end() , [ & ]( const auto & f ) {
	  return( ( f.var == v ) && ( f.value == d ) ); } ) ,
	 sn + "a fact of the goal is a landmark" );
  } );
 for( const auto & o : lm.orderings() )
  check( ( o.first < l.size() ) && ( o.second < l.size() ) &&
	 ( o.first != o.second ) && ( ! lm.initially_true( o.second ) ) ,
	 sn + "an ordering" );
 if( std::string( file ) == "line.sas" ) {
  check( ( l.size() == 1 ) && ( l[ 0 ].var == 0 ) && ( l[ 0 ].value == 4 ) &&
	 ( ! lm.initially_true( 0 ) ) && lm.orderings().empty() &&
	 ( lm.layer( l[ 0 ] ) == 1 ) , sn + "the landmarks of line.sas" );
  const auto pb = lm.possibly_before( task , l[ 0 ] );
  check( ( pb.size() == 1 ) &&
	 ( pb[ 0 ] == std::vector< char >{ 1 , 1 , 1 , 1 , 0 } ) ,
	 sn + "the facts possibly before the cell 4" );
  }
 }

/// the optimal plan of PlanningSearchSolver on threads workers, with the
/// strong stubborn sets or without, with h = 0 (scp 0) or the saturated
/// cost partitioning of scp orders with intPSSHeur heur (over projections
/// with 3, Cartesian abstractions with 4, both with 5), at most states
/// Cartesian abstract states (the default if 0), the landmarks from their
/// facts possibly before them with cartinit 1, from the initial state with
/// 0, and the dead ends of the abstractions not generated with deadends 1

void test_search( const char * file , double opt , int threads ,
		  int stubborn , int scp = 0 , int heur = 3 , int states = 0 ,
		  int cartinit = 1 , int deadends = 1 )
{
 const std::string sn = std::string( file ) + ", PlanningSearchSolver on " +
                        std::to_string( threads ) + " workers, " +
                        "intPSSStubborn " + std::to_string( stubborn ) +
                        ", " + std::to_string( scp ) + " SCP orders, " +
                        "intPSSHeur " + std::to_string( heur ) + ", " +
                        std::to_string( states ) + " Cartesian states, " +
                        "intPSSCartInit " + std::to_string( cartinit ) +
                        ", intPSSDeadEnds " + std::to_string( deadends ) +
                        ": ";
 PlanningBlock p;
 load( p , file );
 auto s = dynamic_cast< PlanningSearchSolver * >(
		    Solver::new_Solver( "PlanningSearchSolver" ) );
 check( s , sn + "the Solver factory" );
 p.register_Solver( s );
 s->set_par( Solver::intMaxThread , threads );
 s->set_par( PlanningSearchSolver::intPSSStubborn , stubborn );
 if( scp > 0 ) {
  s->set_par( PlanningSearchSolver::intPSSHeur , heur );
  s->set_par( PlanningSearchSolver::intPSSSCPOrders , scp );
  if( states > 0 )
   s->set_par( PlanningSearchSolver::intPSSCartStates , states );
  s->set_par( PlanningSearchSolver::intPSSCartInit , cartinit );
  s->set_par( PlanningSearchSolver::intPSSDeadEnds , deadends );
  }
 double cost;
 check( ( s->compute() == Solver::kOK ) &&
	( std::abs( s->get_ub() - opt ) < 1e-9 ) &&
	( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
	p.is_plan( s->get_plan() , & cost ) &&
	( std::abs( cost - opt ) < 1e-9 ) , sn + "the optimal plan" );
 p.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the driver of Fast Downward, if given, for the test of FastDownwardSolver,
 // and the interpreter that runs it
 const std::string driver = ( argc > 1 ) ? argv[ 1 ] : "";
 const std::string python = ( argc > 2 ) ? argv[ 2 ] : "";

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
  test_infrastructure();
  test_design();
  test_future_cost();
  test_state_copy();
  test_groups_labels();
  test_landmarks( "gripper.sas" );
  test_landmarks( "line.sas" );
  for( bool transp : { false , true } ) {
   test_relaxation( "gripper.sas" , 7 , transp );
   test_relaxation( "line.sas" , 3 , transp );
   }
  test_fast_downward( "gripper.sas" , 7 , driver , python );
  test_fast_downward( "line.sas" , 3 , driver , python );
  for( int threads : { 1 , 2 } )
   for( int stubborn : { 0 , 1 } ) {
    for( int scp : { 0 , 1 , 4 } ) {
     test_search( "gripper.sas" , 7 , threads , stubborn , scp );
     test_search( "line.sas" , 3 , threads , stubborn , scp );
     }
    for( int heur : { 4 , 5 } )
     for( int scp : { 1 , 4 } )
      for( int states : { 0 , 4 } )
       for( int cartinit : { 0 , 1 } ) {
	test_search( "gripper.sas" , 7 , threads , stubborn , scp , heur ,
		     states , cartinit );
	test_search( "line.sas" , 3 , threads , stubborn , scp , heur ,
		     states , cartinit );
	}
    for( int heur : { 3 , 4 } )
     for( int deadends : { 0 , 1 } ) {
      test_search( "gripper.sas" , 7 , threads , stubborn , 1 , heur , 0 ,
		   1 , deadends );
      test_search( "line.sas" , 3 , threads , stubborn , 1 , heur , 0 , 1 ,
		   deadends );
      }
    }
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
