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
 * here drives each PlanningRelaxationSolver of PRSBSCfg.txt, with no inner
 * Solver, without and with the table of the states, on both tasks, and
 * finds the optimal plans, the PlanningBlock back at its initial state at
 * the end. The task written by write_sas() is read back the same; given
 * the BlockSolverConfig of FastDownwardSolver as its first argument (say,
 * FDBSCfg.txt, which CMake gives when it finds the driver of Fast
 * Downward), the test also runs each FastDownwardSolver of it (A* with
 * LM-cut and blind A*) on both tasks, also after a change of the initial
 * state, and checks its plans. Each
 * PlanningSearchSolver of PSSBSCfg.txt, one per variant, finds the optimal
 * plans of both tasks: by A* and by HDA* on two workers, with the strong
 * stubborn sets and without, with no inner Solver (a uniform-cost search)
 * or with the saturated cost partitioning over projections, over Cartesian
 * abstractions or over both as the heuristic, and with the satisficing
 * search before A*; the cost partitionings maxed with the heuristic of
 * intPSSHeur 0 and 1 [see intPSSMaxSCP], each a PlanningSearchSolver of
 * PSSBSCfg-Max.txt, find them with at most the expansions of the
 * uniform-cost search and of the cost partitionings alone, and that of
 * PSSBSCfg-Bad.txt refuses its intPSSMaxSCP.
 * On random small tasks, with operators of zero cost among them, the LM-cut
 * heuristic of PlanningLMCut is checked against the optimal cost in every
 * state, each of its landmarks against the plans, and the h^2 mutexes of
 * PlanningH2 against the relevant states, the task pruned by them keeping
 * its optimal cost; on them and on line.sas and gripper.sas, the tables of
 * a dual solution written here [see PlanningBlock::get_dual_distances()]
 * bound the optimal cost from below in every state (on line.sas they are
 * equal to it), do not depend on the potentials of the dual solution, and
 * give bounds h_P <= h_T; each PlanningSearchSolver of PSSBSCfg-Tables.txt,
 * with a CDASolver written here that gives such dual solutions, keeps
 * their tables, refuses those above their own bound and those that
 * disagree with the ones kept, and finds the optimal plans. On line.sas
 * and gripper.sas, the landmark rows follow the initial state and are
 * satisfied by the optimal plans, also with the options read from
 * BCfg-S-LM.txt and BCfg-Choose.txt. On gripper.sas no
 * transport row is violated by the operators of random walks, the optimal
 * plan without the moves of the robot violates some, and the rows added
 * follow the initial state. The continuous relaxations with the pair rows,
 * the graphs shrunk by bisimulation and those disambiguated by the h^2
 * mutexes are compared with those without, by a HiGHSMILPSolver if the
 * build has one [see test_relaxations.cpp]. On lights.sas and rotate.sas, with
 * conditional effects, the plans are checked, write_sas() and netCDF read
 * them back, PlanningSASTask and PlanningBlock::apply_op() agree in every
 * reachable state, the flows of kStatic and kGroups carry the optimal plan,
 * kTimeExpanded and kStar and the pruning by h^2 refuse the task, and each
 * PlanningSearchSolver of PSSBSCfg-Cond.txt finds the optimal plan (7 and
 * 3), on lights.sas the saturated cost partitionings over the projections
 * with at most the expansions of h = 0, or refuses the Cartesian
 * abstractions; on a task written here, the last effect that fires on a
 * variable wins. On derived.sas, with axioms, the same is checked,
 * chg_init() refuses a derived variable, each PlanningSearchSolver of
 * PSSBSCfg-Axioms.txt finds the optimal plan (3), and so does each
 * PlanningRelaxationSolver of PRSBSCfg.txt; on tasks written here, a
 * condition on a derived variable makes the saturated cost partitionings
 * refuse it, set_plan_solution() follows a plan in the extended states,
 * rules with empty bodies are read back from netCDF, and the malformed
 * axioms are refused.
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

#include <filesystem>

#include <fstream>

#include <functional>

#include <iostream>

#include <map>

#include <memory>

#include <numeric>

#include <queue>

#include <random>

#include <set>

#include <sstream>

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "LinearFunction.h"

#include "PlanningBlock.h"

#include "PlanningLandmarks.h"

#include "PlanningMutexes.h"

#include "FastDownwardSolver.h"

#include "PlanningRelaxationSolver.h"

#include "PlanningSASTask.h"

#include "PlanningSearchSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

/// the test of test_relaxations.cpp: the number of failed checks
int test_relaxations( void );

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

/// the Solver of the BlockSolverConfig of \p file, registered to \p pb in
/// their order

std::vector< Solver * > attach( PlanningBlock & pb , const std::string & file )
{
 std::unique_ptr< BlockSolverConfig > bsc( dynamic_cast< BlockSolverConfig * >(
				     Configuration::deserialize( file ) ) );
 if( ! bsc )
  throw( std::invalid_argument( file + " is not a BlockSolverConfig" ) );
 bsc->apply( & pb );
 return( bsc->get_Solvers( & pb ) );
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
/// a random task of nv variables of domains of at most dmax values and no
/// operators, some of zero cost

void random_task( PlanningBlock & pb , std::mt19937 & rng , Index nv ,
		  Index dmax , Index no )
{
 std::uniform_int_distribution< Index > dsize( 2 , dmax );
 std::vector< Index > dom( nv );
 for( auto & d : dom )
  d = dsize( rng );
 std::vector< Index > init( nv );
 for( Index v = 0 ; v < nv ; ++v )
  init[ v ] = std::uniform_int_distribution< Index >( 0 , dom[ v ] - 1 )(
									rng );
 std::vector< PlanningBlock::Prevail > goal;
 for( Index v = 0 ; v < nv ; ++v )
  if( ( v == 0 ) || ( rng() % 2 ) )
   goal.emplace_back( v , std::uniform_int_distribution< Index >(
				 0 , dom[ v ] - 1 )( rng ) );
 std::vector< PlanningBlock::Operator > ops( no );
 for( Index o = 0 ; o < no ; ++o ) {
  auto & op = ops[ o ];
  op.f_name = "o" + std::to_string( o );
  op.f_cost = double( rng() % 4 );  // 0 to 3
  for( Index v = 0 ; v < nv ; ++v ) {
   const auto r = rng() % 6;
   const auto val = [ & ]() {
    return( std::uniform_int_distribution< Index >( 0 , dom[ v ] - 1 )(
								     rng ) );
    };
   if( r == 0 )
    op.f_prevail.emplace_back( v , val() );
   else
    if( r <= 2 ) {
     const int pre = ( r == 1 ) ? int( val() ) : -1;
     Index post = val();
     if( int( post ) == pre )
      post = ( post + 1 ) % dom[ v ];
     op.f_effect.push_back( { v , pre , post } );
     }
   }
  if( op.f_effect.empty() )
   op.f_effect.push_back( { 0 , -1 , std::uniform_int_distribution< Index >(
					   0 , dom[ 0 ] - 1 )( rng ) } );
  }
 pb.load( std::move( dom ) , std::move( init ) , std::move( goal ) ,
	  std::move( ops ) );
 }

/*--------------------------------------------------------------------------*/
/// the states of the task of pb, by their mixed-radix number

struct StateSpace {
 explicit StateSpace( const PlanningBlock & pb ) : f_pb( pb ) {
  f_n = 1;
  for( Index v = 0 ; v < pb.get_NVars() ; ++v )
   f_n *= pb.get_Domain( v );
  }

 std::vector< Index > state( Index k ) const {
  std::vector< Index > s( f_pb.get_NVars() );
  for( Index v = 0 ; v < s.size() ; ++v ) {
   s[ v ] = k % f_pb.get_Domain( v );
   k /= f_pb.get_Domain( v );
   }
  return( s );
  }

 Index number( const std::vector< Index > & s ) const {
  Index k = 0;
  for( Index v = s.size() ; v-- > 0 ; )
   k = k * f_pb.get_Domain( v ) + s[ v ];
  return( k );
  }

 /// the optimal cost from state k, +inf if none, the operators in skip
 /// left out
 double hstar( Index k , const std::vector< bool > & skip = {} ) const {
  std::vector< double > dist( f_n , Inf< double >() );
  using QE = std::pair< double , Index >;
  std::priority_queue< QE , std::vector< QE > , std::greater< QE > > q;
  dist[ k ] = 0;
  q.push( { 0 , k } );
  while( ! q.empty() ) {
   const auto [ d , u ] = q.top();
   q.pop();
   if( d > dist[ u ] )
    continue;
   auto s = state( u );
   if( f_pb.is_goal( s ) )
    return( d );
   for( Index o = 0 ; o < f_pb.get_NOps() ; ++o ) {
    if( ( ! skip.empty() && skip[ o ] ) || ! f_pb.applicable( o , s ) )
     continue;
    auto t = s;
    f_pb.apply_op( o , t );
    const Index w = number( t );
    const double nd = d + f_pb.get_Op( o ).f_cost;
    if( nd < dist[ w ] ) {
     dist[ w ] = nd;
     q.push( { nd , w } );
     }
    }
   }
  return( Inf< double >() );
  }

 const PlanningBlock & f_pb;
 Index f_n;
 };

/*--------------------------------------------------------------------------*/
/// LM-cut against the optimal cost on random tasks, and its landmarks

void test_lmcut( void )
{
 const std::string sn = "PlanningLMCut: ";

 // line.sas: three cuts, each with the jump, of cost 1
 {
  PlanningBlock p;
  load( p , "line.sas" );
  PlanningLMCut lm( p );
  std::vector< PlanningLMCut::Landmark > lms;
  const double h = lm.compute( p.get_Init() , & lms );
  bool ok = ( std::abs( h - 3 ) < 1e-9 ) && ( lms.size() == 3 );
  for( const auto & l : lms )
   ok = ok && std::binary_search( l.f_ops.begin() , l.f_ops.end() ,
				  Index( 4 ) ) && ( l.f_cost == 1 );
  check( ok , sn + "line.sas" );
  }

 std::mt19937 rng( 20261209 );
 for( int t = 0 ; t < 300 ; ++t ) {
  PlanningBlock p;
  random_task( p , rng , 2 + t % 3 , 3 , 4 + t % 7 );
  StateSpace ss( p );
  PlanningLMCut lm( p );
  bool ok = true;
  for( Index k = 0 ; k < ss.f_n ; ++k ) {
   const double hs = ss.hstar( k );
   std::vector< PlanningLMCut::Landmark > lms;
   const double h = lm.compute( ss.state( k ) , & lms );
   if( h > hs + 1e-9 )
    ok = false;
   double sum = 0;
   for( const auto & l : lms ) {
    sum += l.f_cost;
    ok = ok && ( l.f_cost > 0 );
    // a landmark: with its operators left out there is no plan
    std::vector< bool > skip( p.get_NOps() , false );
    for( auto o : l.f_ops )
     skip[ o ] = true;
    if( ss.hstar( k , skip ) < Inf< double >() )
     ok = false;
    }
   if( ( h < Inf< double >() ) && ( std::abs( sum - h ) > 1e-9 ) )
    ok = false;
   }
  check( ok , sn + "random task " + std::to_string( t ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// the potentials pi[ i ][ n ] of the nodes of the flows of p, 0 for those
/// not given

void set_potentials( PlanningBlock & p ,
		     const std::vector< std::vector< double > > & pi )
{
 for( Index i = 0 ; i < p.get_number_flows() ; ++i ) {
  auto mcf = p.get_flow( i );
  for( Index n = 0 ; n < mcf->get_NNodes() ; ++n )
   mcf->set_pi( ( i < pi.size() ) && ( n < pi[ i ].size() ) ? pi[ i ][ n ]
		                                             : 0.0 , n );
  }
 }

/*--------------------------------------------------------------------------*/
/// writes into p, of kStatic or kGroups, the dual solution of the cost of
/// each operator split evenly among its linking rows, with the potentials
/// 0; false if p has no linking rows

bool uniform_duals( PlanningBlock & p )
{
 p.generate_abstract_variables();
 p.generate_abstract_constraints();
 p.generate_objective();
 auto link = p.get_static_constraint_v< FRowConstraint >( "Link" );
 if( ! link )
  return( false );

 // the operators of each row, those with coefficient -1, and the rows of
 // each operator
 std::map< const Variable * , Index > op_of;
 for( Index o = 0 ; o < p.get_NOps() ; ++o )
  op_of[ & p.get_x( o ) ] = o;
 std::vector< std::vector< Index > > ops( link->size() );
 std::vector< Index > nrows( p.get_NOps() , 0 );
 for( Index k = 0 ; k < link->size() ; ++k ) {
  auto lf = static_cast< LinearFunction * >( ( *link )[ k ].get_function() );
  for( Index j = 0 ; j < lf->get_num_active_var() ; ++j )
   if( lf->get_coefficient( j ) < 0 ) {
    const auto o = op_of.at( lf->get_active_var( j ) );
    ops[ k ].push_back( o );
    ++nrows[ o ];
    }
  }
 for( Index k = 0 ; k < link->size() ; ++k ) {
  double y = Inf< double >();
  for( auto o : ops[ k ] )
   y = std::min( y , p.get_Op( o ).f_cost / double( nrows[ o ] ) );
  ( *link )[ k ].set_dual( y );
  }
 set_potentials( p , {} );
 return( true );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/// the distances of PlanningBlock::get_dual_distances() of all the flows

std::vector< std::vector< double > > dual_distances( const PlanningBlock & p )
{
 std::vector< std::vector< double > > d( p.get_number_flows() );
 for( Index i = 0 ; i < d.size() ; ++i )
  p.get_dual_distances( i , d[ i ] );
 return( d );
 }

/*--------------------------------------------------------------------------*/
/// the tables of the dual solution of uniform_duals() [see
/// PlanningBlock::get_dual_distances()], whose bound h_P is 0 and h_T the
/// sum of the distances; h_T is at most the optimal cost in every state
/// (equal to it if exact), and the potentials minus half the distances (at
/// most 1000) give h_P = h_T / 2 and the same h_T; a potential that makes
/// the reduced cost of an arc into the sink negative is refused

void dual_tables( PlanningBlock & p , const std::string & sn , bool exact )
{
 const bool link = uniform_duals( p );
 check( link , sn + "the linking rows" );
 if( ! link )
  return;

 const Index nf = p.get_number_flows();
 const auto set_pi = [ & ]( const std::vector< std::vector< double > > & pi ) {
  set_potentials( p , pi );
  };
 const auto tables = [ & ]( void ) { return( dual_distances( p ) ); };
 const auto sum = [ & ]( const std::vector< std::vector< double > > & t ,
			 const std::vector< Index > & s ) {
  double h = 0;
  for( Index i = 0 ; i < nf ; ++i )
   h += t[ i ][ p.get_state_node( i , s ) ];
  return( h );
  };

 std::vector< std::vector< double > > pi( nf );
 set_pi( pi );
 const auto d0 = tables();
 for( Index i = 0 ; i < nf ; ++i ) {
  pi[ i ].resize( d0[ i ].size() );
  for( Index n = 0 ; n < d0[ i ].size() ; ++n )
   pi[ i ][ n ] = - std::min( d0[ i ][ n ] , 1000.0 ) / 2;
  }
 set_pi( pi );
 const auto d1 = tables();

 StateSpace ss( p );
 bool ok = true;
 for( Index k = 0 ; k < ss.f_n ; ++k ) {
  const auto s = ss.state( k );
  const double hs = ss.hstar( k );
  const double h0 = sum( d0 , s );
  if( ( h0 > hs + 1e-9 ) || ( exact && ( ( h0 < hs - 1e-9 ) ||
					  ( ( hs == Inf< double >() ) !=
					    ( h0 == Inf< double >() ) ) ) ) )
   ok = false;
  if( h0 == Inf< double >() ) {
   ok = ok && ( sum( d1 , s ) == Inf< double >() );
   continue;
   }
  double hp = 0;
  for( Index i = 0 ; i < nf ; ++i )
   hp -= pi[ i ][ p.get_state_node( i , s ) ];
  const double h1 = hp + sum( d1 , s );
  ok = ok && ( hp <= h1 + 1e-9 ) &&
       ( std::abs( h1 - h0 ) <= 1e-9 * ( 1 + h0 ) ) &&
       ( ( h0 > 1000 ) || ( std::abs( 2 * hp - h0 ) <= 1e-9 * ( 1 + h0 ) ) );
  }
 check( ok , sn + "h_P <= h_T <= h^* in every state" );

 for( auto & v : pi[ 0 ] )
  v = -1;
 set_pi( pi );
 bool thrown = false;
 try {
  ( void ) tables();
  }
 catch( PlanningBlock::NegativeReducedCost & ) {
  thrown = true;
  }
 check( thrown , sn + "a negative reduced cost refused" );
 }

/// the tables of the dual solutions on line.sas, gripper.sas and random
/// tasks, for kStatic and kGroups, with the labels combined and not

void test_dual_tables( void )
{
 const std::string sn = "PlanningBlock::get_dual_distances, ";
 using SC = SimpleConfiguration< std::pair< int , double > >;
 for( const char * file : { "line.sas" , "gripper.sas" } )
  for( int st : { PlanningBlock::kStatic , PlanningBlock::kGroups } )
   for( bool lc : { false , true } ) {
    PlanningBlock p;
    load( p , file );
    p.set_label_combination( lc );
    SC sc( { st , 10 } );
    p.set_structure( & sc );
    dual_tables( p , sn + file + ", " + struct_name( st ) +
		 ( lc ? " with labels: " : ": " ) ,
		 std::string( file ) == "line.sas" );
    }

 std::mt19937 rng( 20261223 );
 for( int t = 0 ; t < 100 ; ++t ) {
  PlanningBlock p;
  random_task( p , rng , 2 + t % 3 , 3 , 4 + t % 7 );
  p.set_label_combination( t % 2 );
  SC sc( { t % 4 < 2 ? PlanningBlock::kStatic : PlanningBlock::kGroups ,
	   10 } );
  p.set_structure( & sc );
  dual_tables( p , sn + "random task " + std::to_string( t ) + ": " ,
	       false );
  }
 }

/*--------------------------------------------------------------------------*/
/// the inner CDASolver of TestTables: in the state s of its PlanningBlock,
/// of kStatic or kGroups, the dual solution of uniform_duals() with the
/// potentials minus the distances d_i truncated at d_i( n_i( s ) ), which
/// stays dual feasible, its value at s, \sum_i d_i( n_i( s ) ), being the
/// lower bound; with f_mode 1 half of both, and with 2 the lower bound less
/// 1 from the second compute() on, as an inexact Solver can give

class TableTestSolver : public CDASolver
{
 public:

 static inline int f_mode = 0;  ///< see the class comments

 int compute( bool changedvars = true ) override {
  auto & p = *static_cast< PlanningBlock * >( get_Block() );
  uniform_duals( p );
  const auto d = dual_distances( p );
  const double h = ( f_mode == 1 ) ? 0.5 : 1.0;
  const std::vector< Index > s( p.get_Init().begin() , p.get_Init().end() );
  std::vector< std::vector< double > > pi( d.size() );
  f_lb = 0;
  for( Index i = 0 ; i < d.size() ; ++i ) {
   const double c = d[ i ][ p.get_state_node( i , s ) ];
   if( c == Inf< double >() )
    return( kInfeasible );
   pi[ i ].resize( d[ i ].size() );
   for( Index n = 0 ; n < d[ i ].size() ; ++n )
    pi[ i ][ n ] = - h * std::min( d[ i ][ n ] , c );
   f_lb += h * c;
   }
  set_potentials( p , pi );
  if( ( f_mode == 2 ) && ( f_calls++ > 0 ) )
   f_lb -= 1;
  return( kOK );
  }

 [[nodiscard]] OFValue get_lb( void ) override { return( f_lb ); }

 [[nodiscard]] OFValue get_ub( void ) override {
  return( Inf< OFValue >() );
  }

 void get_var_solution( Configuration * solc = nullptr ) override {}

 /// the dual solution is written by compute()
 void get_dual_solution( Configuration * solc = nullptr ) override {}

 void add_Modification( sp_Mod & mod ) override {}

 private:

 double f_lb = 0;
 int f_calls = 0;

 SMSpp_insert_in_factory_h;
 };

 }  // end( namespace )

SMSpp_insert_in_factory_cpp_0( TableTestSolver );

namespace {

/*--------------------------------------------------------------------------*/
/// PlanningSearchSolver with the dual solutions of TableTestSolver
/// (HeurBSCfg-Dual.txt) as their tables [see intPSSDualTables] on kStatic,
/// each case run by the row of PSSBSCfg-Tables.txt with its intPSSHeur and
/// intPSSDualTables:
/// exact ones are all kept as tables, which every bit of intPSSDualTables
/// makes for the dual solutions it names alone; those whose tables exceed
/// their own bound are refused; with bounds below the value of the dual
/// solutions, the disagreement of the dual solutions kept stops the search
/// with the potentials, while with the tables the dual solution is not kept

void test_tables_search( void )
{
 using SC = SimpleConfiguration< std::pair< int , double > >;
 using Ok = std::function< bool( bool , std::uint64_t , std::uint64_t ,
				 std::uint64_t ) >;
 const auto run = [ & ]( const char * file , double opt , int heur ,
			 int tables , int mode , const std::string & what ,
			 const Ok & ok ) {
  const std::string sn = std::string( file ) + ", PlanningSearchSolver "
                         "with intPSSDualTables " + std::to_string( tables ) +
                         ": " + what;
  PlanningBlock p;
  load( p , file );
  SC sc( { PlanningBlock::kStatic , 10 } );
  p.set_structure( & sc );
  PlanningSearchSolver * s = nullptr;
  for( auto slv : attach( p , "PSSBSCfg-Tables.txt" ) )
   if( auto t = dynamic_cast< PlanningSearchSolver * >( slv ) )
    if( ( t->get_int_par( PlanningSearchSolver::intPSSHeur ) == heur ) &&
	( t->get_int_par( PlanningSearchSolver::intPSSDualTables ) ==
	  tables ) )
     s = t;
  check( s , sn + " (the row of PSSBSCfg-Tables.txt)" );
  if( ! s ) {
   p.unregister_Solvers( true );
   return;
   }
  TableTestSolver::f_mode = mode;
  bool thrown = false;
  int st = Solver::kError;
  try {
   st = s->compute();
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  double cost = -1;
  const bool plan = ( ! thrown ) && ( st == Solver::kOK ) &&
                    ( std::abs( s->get_ub() - opt ) < 1e-9 ) &&
                    p.is_plan( s->get_plan() , & cost ) &&
                    ( std::abs( cost - opt ) < 1e-9 );
  check( ok( thrown || plan , s->get_dual_tables_kept() ,
	     s->get_dual_tables_last() , s->get_dual_tables_refused() ) &&
	 ( thrown || plan ) , sn );
  check( thrown == ( ( mode == 2 ) && ( tables == 0 ) ) ,
	 sn + " (the search stopped)" );
  p.unregister_Solvers( true );
  };

 for( const auto & [ file , opt ] : { std::pair( "line.sas" , 3.0 ) ,
				      std::pair( "gripper.sas" , 7.0 ) } ) {
  run( file , opt , 2 , 1 , 0 , "the exact dual solutions kept as tables" ,
       []( bool , auto kept , auto last , auto refused ) {
	return( ( kept > 0 ) && ( last == 0 ) && ( refused == 0 ) ); } );
  run( file , opt , 2 , 1 , 1 , "the tables above their bound refused" ,
       []( bool , auto , auto , auto refused ) {
	return( refused > 0 ); } );
  run( file , opt , 1 , 1 , 0 , "bit 0, the dual solutions kept" ,
       []( bool , auto kept , auto last , auto refused ) {
	return( ( kept > 0 ) && ( last == 0 ) && ( refused == 0 ) ); } );
  run( file , opt , 1 , 2 , 0 , "bit 1, the last dual solution" ,
       []( bool , auto kept , auto last , auto refused ) {
	return( ( kept == 0 ) && ( last > 0 ) && ( refused == 0 ) ); } );
  run( file , opt , 1 , 3 , 0 , "bits 0 and 1" ,
       []( bool , auto kept , auto last , auto refused ) {
	return( ( kept > 0 ) && ( last > 0 ) && ( refused == 0 ) ); } );
  }
 run( "line.sas" , 3 , 2 , 0 , 2 , "the potentials disagree" ,
      []( bool , auto , auto , auto ) { return( true ); } );
 run( "line.sas" , 3 , 2 , 1 , 2 , "the tables disagree" ,
      []( bool , auto , auto , auto refused ) { return( refused > 0 ); } );
 }

/*--------------------------------------------------------------------------*/
/// the h^2 mutexes against the relevant states on random tasks, and the
/// optimal cost of the pruned task

void test_h2( void )
{
 const std::string sn = "PlanningH2: ";
 std::mt19937 rng( 9122026 );
 Index pruned = 0;
 for( int t = 0 ; t < 300 ; ++t ) {
  PlanningBlock p;
  random_task( p , rng , 2 + t % 4 , 3 , 3 + t % 9 );
  StateSpace ss( p );
  PlanningH2 h2( p );
  const int status = h2.compute( 10 , 64 );
  bool ok = ( status == PlanningH2::kDone ) ||
            ( status == PlanningH2::kUnsolvable );

  // the relevant states: reachable from s_0, and with a plan
  std::vector< bool > reach( ss.f_n , false );
  std::vector< Index > stack = { ss.number( p.get_Init() ) };
  reach[ stack.back() ] = true;
  while( ! stack.empty() ) {
   const auto s = ss.state( stack.back() );
   stack.pop_back();
   for( Index o = 0 ; o < p.get_NOps() ; ++o )
    if( p.applicable( o , s ) ) {
     auto u = s;
     p.apply_op( o , u );
     if( ! reach[ ss.number( u ) ] ) {
      reach[ ss.number( u ) ] = true;
      stack.push_back( ss.number( u ) );
      }
     }
   }
  std::vector< bool > rel( ss.f_n , false );
  for( Index k = 0 ; k < ss.f_n ; ++k )
   rel[ k ] = reach[ k ] && ( ss.hstar( k ) < Inf< double >() );
  const double opt = ss.hstar( ss.number( p.get_Init() ) );
  if( ( status == PlanningH2::kUnsolvable ) && ( opt < Inf< double >() ) )
   ok = false;

  const auto & dead = h2.get_dead_ops();
  for( Index k = 0 ; k < ss.f_n ; ++k ) {
   if( ! rel[ k ] )
    continue;
   const auto s = ss.state( k );
   for( Index v = 0 ; v < s.size() ; ++v )
    for( Index w = v ; w < s.size() ; ++w )
     if( h2.is_mutex( v , s[ v ] , w , s[ w ] ) )
      ok = false;
   for( Index o = 0 ; o < p.get_NOps() ; ++o )
    if( p.applicable( o , s ) &&
	std::binary_search( dead.begin() , dead.end() , o ) ) {
     auto u = s;
     p.apply_op( o , u );
     if( rel[ ss.number( u ) ] )
      ok = false;
     }
   }

  // the pruned task has the same optimal cost
  PlanningBlock q;
  {
   std::vector< Index > dom( p.get_NVars() );
   for( Index v = 0 ; v < dom.size() ; ++v )
    dom[ v ] = p.get_Domain( v );
   std::vector< PlanningBlock::Operator > ops;
   for( Index o = 0 ; o < p.get_NOps() ; ++o )
    ops.push_back( p.get_Op( o ) );
   q.load( std::move( dom ) , std::vector< Index >( p.get_Init() ) ,
	   std::vector< PlanningBlock::Prevail >( p.get_Goal() ) ,
	   std::move( ops ) );
   }
  q.prune_task( 10 , 64 );
  pruned += q.get_pruned_ops().size();
  StateSpace sq( q );
  const double optq = sq.hstar( sq.number( q.get_Init() ) );
  if( ( optq != opt ) && ! ( std::isinf( optq ) && std::isinf( opt ) ) )
   ok = false;
  for( Index o = 0 ; o < q.get_NOps() ; ++o )
   if( q.get_Op( o ).f_name != p.get_Op( q.get_original_op( o ) ).f_name )
    ok = false;
  check( ok , sn + "random task " + std::to_string( t ) );
  }
 check( pruned > 0 , sn + "some operator pruned" );
 }

/*--------------------------------------------------------------------------*/
/// the transport rows on gripper.sas: none is violated by the counts of the
/// operators of random walks from the initial state, those of the optimal
/// plan without the moves of the robot violate some, and the rows added to
/// kStatic and kGroups follow the initial state

void test_transport_rows( void )
{
 const std::string sn = "transport rows: ";
 const std::vector< Index > plan = { 2 , 0 , 7 , 1 , 4 , 0 , 9 };

 PlanningBlock p;
 load( p , "gripper.sas" );
 const Index no = p.get_NOps();

 // every sequence of applicable operators satisfies every row, a goal
 // being not needed
 std::mt19937 gen( 7 );
 bool ok = true;
 for( int k = 0 ; ( k < 200 ) && ok ; ++k ) {
  std::vector< Index > s = p.get_Init();
  std::vector< double > Y( no , 0 );
  const int len = std::uniform_int_distribution< int >( 0 , 20 )( gen );
  for( int t = 0 ; t < len ; ++t ) {
   std::vector< Index > ops;
   for( Index o = 0 ; o < no ; ++o )
    if( p.applicable( o , s ) )
     ops.push_back( o );
   if( ops.empty() )
    break;
   const auto o = ops[ std::uniform_int_distribution< std::size_t >(
					 0 , ops.size() - 1 )( gen ) ];
   p.apply_op( o , s );
   Y[ o ] += 1;
   }
  std::vector< PlanningBlock::TransportCut > cuts;
  p.separate_transport_rows( Y , cuts );
  ok = cuts.empty();
  }
 check( ok , sn + "the random walks violate none" );

 // the optimal plan without the moves of the robot (variable 0): a ball
 // picked in one room and dropped in the other needs one
 std::vector< double > Y( no , 0 );
 for( auto o : plan ) {
  bool move = false;
  for( const auto & e : p.get_Op( o ).f_effect )
   move = move || ( e.f_var == 0 );
  if( ! move )
   Y[ o ] += 1;
  }
 std::vector< PlanningBlock::TransportCut > cuts;
 p.separate_transport_rows( Y , cuts );
 bool robot = ! cuts.empty();
 for( const auto & c : cuts )
  robot = robot && ( c.f_v == 0 );
 check( robot , sn + "the plan without moves violates rows of the robot" );

 for( int st : { int( PlanningBlock::kStatic ) ,
		 int( PlanningBlock::kGroups ) } ) {
  const std::string ss = sn + "structure " + std::to_string( st ) + ", ";
  PlanningBlock g;
  load( g , "gripper.sas" );
  SimpleConfiguration< int > sc( st );
  g.set_structure( & sc );
  g.generate_abstract_variables();
  g.generate_abstract_constraints();
  g.generate_objective();
  g.add_transport_rows( cuts );
  g.add_transport_rows( cuts );  // the second time adds nothing
  check( ( g.get_transport_rows().size() == cuts.size() ) &&
	 ( g.get_transport_cuts() == cuts ) , ss + "the rows added once" );
  g.set_plan_solution( plan );
  check( g.is_feasible( true ) , ss + "the optimal plan satisfies them" );

  // the right-hand side is [ s( u ) = b ] [ s( v ) \in S ] in every state
  const auto rhs_ok = [ & ]( void ) {
   const auto & s = g.get_Init();
   auto row = g.get_transport_rows().begin();
   bool r = true;
   for( const auto & c : g.get_transport_cuts() ) {
    const bool in = std::binary_search( c.f_S.begin() , c.f_S.end() ,
					s[ c.f_v ] );
    r = r && ( row->get_rhs() == ( ( s[ c.f_u ] == c.f_b ) && in ? 1 : 0 ) );
    ++row;
    }
   return( r );
   };
  check( rhs_ok() , ss + "the right-hand sides at s_0" );
  std::vector< Index > s = g.get_Init();
  for( Index k = 0 ; k < 3 ; ++k )
   g.apply_op( plan[ k ] , s );
  std::vector< int > x( s.begin() , s.end() );
  g.chg_init( x , Block::Range( 0 , x.size() ) );
  check( rhs_ok() , ss + "the right-hand sides after three steps" );
  }
 }

/*--------------------------------------------------------------------------*/
/// the landmark rows of kStatic and kGroups, on line.sas and gripper.sas

void test_landmark_rows( void )
{
 const std::string sn = "landmark rows: ";

 for( int st : { int( PlanningBlock::kStatic ) ,
		 int( PlanningBlock::kGroups ) } ) {
  // line.sas: the three cuts at cell 0, the rows following the initial
  // state; with the jump of cost 3 the plan { 4 } satisfies them all
  PlanningBlock p;
  load( p , "line.sas" );
  p.set_landmark_rows();
  SimpleConfiguration< int > sc( st );
  p.set_structure( & sc );
  p.generate_abstract_variables();
  p.generate_abstract_constraints();
  p.generate_objective();
  check( ( p.get_landmarks().size() == 3 ) &&
	 ( p.get_landmark_rows().size() == 3 ) ,
	 sn + "line.sas, three rows, structure " + std::to_string( st ) );
  p.set_plan_solution( { 4 } );
  check( p.is_feasible( true ) , sn + "line.sas, the plan { 4 }, "
	 "structure " + std::to_string( st ) );
  p.set_plan_solution( { 0 , 1 , 2 , 3 } );
  check( p.is_feasible( true ) , sn + "line.sas, the plan of the steps, "
	 "structure " + std::to_string( st ) );

  // at cell 3 a step of cost 1 is optimal, and the rows say so
  std::vector< int > s3 = { 3 };
  p.chg_init( s3 , Block::Range( 0 , 1 ) );
  // the rows of cell 0 stay, those not landmarks at cell 3 with left-hand
  // side 0
  const auto on = [ & ]( void ) {
   Index n = 0;
   for( Index i = 0 ; i < p.get_landmarks().size() ; ++i )
    n += p.is_landmark_on( i ) ? 1 : 0;
   return( n );
   };
  bool ok = ( p.get_landmarks().size() == p.get_landmark_rows().size() ) &&
            ( p.get_landmarks().size() >= 3 ) && ( on() > 0 );
  auto row = p.get_landmark_rows().begin();
  for( Index i = 0 ; i < p.get_landmarks().size() ; ++i , ++row ) {
   const auto & L = p.get_landmarks()[ i ];
   if( p.is_landmark_on( i ) )
    ok = ok && std::binary_search( L.begin() , L.end() , Index( 3 ) ) &&
         ( row->get_lhs() == 1 );
   else
    ok = ok && ( row->get_lhs() == 0 );
   }
  check( ok , sn + "line.sas at cell 3, structure " + std::to_string( st ) );
  const auto rows = p.get_landmark_rows().size();
  std::vector< int > s0 = { 0 };
  p.chg_init( s0 , Block::Range( 0 , 1 ) );
  check( ( on() == 3 ) && ( p.get_landmark_rows().size() == rows ) ,
	 sn + "line.sas back at cell 0, structure " + std::to_string( st ) );

  // gripper.sas: the optimal plan satisfies the rows
  PlanningBlock g;
  load( g , "gripper.sas" );
  g.set_landmark_rows();
  g.set_structure( & sc );
  g.generate_abstract_variables();
  g.generate_abstract_constraints();
  g.generate_objective();
  g.set_plan_solution( { 2 , 0 , 7 , 1 , 4 , 0 , 9 } );
  check( ( ! g.get_landmarks().empty() ) && g.is_feasible( true ) ,
	 sn + "gripper.sas, the optimal plan, structure " +
	 std::to_string( st ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// the options of the BlockConfig read from the files BCfg-S-LM.txt and
/// BCfg-Choose.txt

void test_config_options( void )
{
 const std::string sn = "the options of the BlockConfig: ";

 const auto apply = []( PlanningBlock & pb , const char * file ) {
  auto c = Configuration::deserialize( file );
  auto bc = dynamic_cast< BlockConfig * >( c );
  if( ! bc ) {
   delete c;
   throw( std::invalid_argument( std::string( file ) + " is not a "
				 "BlockConfig" ) );
   }
  bc->apply( & pb );
  delete bc;
  };

 // line.sas: no operator is dead, and the three landmark rows are there
 PlanningBlock p;
 load( p , "line.sas" );
 apply( p , "BCfg-S-LM.txt" );
 p.generate_abstract_variables();
 p.generate_abstract_constraints();
 p.generate_objective();
 check( ( p.get_structure_type() == PlanningBlock::kStatic ) &&
	p.has_landmark_rows() && ( p.get_landmarks().size() == 3 ) &&
	p.get_pruned_ops().empty() && ( p.get_NOps() == 5 ) ,
	sn + "BCfg-S-LM.txt on line.sas" );

 // gripper.sas: kChoose takes kStatic or kGroups, with its flows
 PlanningBlock g;
 load( g , "gripper.sas" );
 apply( g , "BCfg-Choose.txt" );
 const int st = g.get_structure_type();
 check( ( ( st == PlanningBlock::kStatic ) ||
	  ( st == PlanningBlock::kGroups ) ) &&
	( g.get_number_flows() > 0 ) , sn + "BCfg-Choose.txt on gripper.sas" );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the depth-first branch-and-bound of the PlanningRelaxationSolver \p s on
/// the prefixes of the plans of the task of \p p, whose initial state is
/// \p init, with h = 0: the cost of the plan found, which must be the
/// optimum \p opt, and the plan itself

void test_relaxation( PlanningBlock & p , const std::vector< Index > & init ,
		      double opt , PlanningRelaxationSolver * s ,
		      const std::string & file )
{
 const bool transp =
  s->get_int_par( PlanningRelaxationSolver::intPRSTransp ) != 0;
 const std::string sn = file + ", PlanningRelaxationSolver" +
                        ( transp ? " with the table: " : ": " );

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
 }

/// the depth-first branch-and-bound above for each PlanningRelaxationSolver
/// of PRSBSCfg.txt, and a PlanningStepChange read back from netCDF

void test_relaxation( const char * file , double opt )
{
 PlanningBlock p;
 load( p , file );
 const auto init = p.get_Init();
 const auto slvs = attach( p , "PRSBSCfg.txt" );
 check( ! slvs.empty() , std::string( file ) + ": PRSBSCfg.txt" );
 for( auto slv : slvs ) {
  auto s = dynamic_cast< PlanningRelaxationSolver * >( slv );
  check( s , std::string( file ) + ": a PlanningRelaxationSolver" );
  if( s )
   test_relaxation( p , init , opt , s , file );
  }
 p.unregister_Solvers( true );

 // a PlanningStepChange and its netCDF round trip
 const std::string sn = std::string( file ) + ", PlanningRelaxationSolver: ";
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

/// write_sas() read back by load(), and, given the BlockSolverConfig
/// \p fdbsc of FastDownwardSolver, the plans of each of its Solver

void test_fast_downward( const char * file , double opt ,
			 const std::string & fdbsc )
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

 if( fdbsc.empty() )
  return;

 // the 1st Solver, A* with LM-cut, refuses a task with conditional effects
 // or axioms, which LM-cut does not support in Fast Downward; the others
 // solve it
 const bool refused = p.has_conditional_effects() || p.has_axioms();
 Block::Index k = 0;
 for( auto slv : attach( p , fdbsc ) ) {
  auto s = dynamic_cast< FastDownwardSolver * >( slv );
  check( s , sn + "a FastDownwardSolver in " + fdbsc );
  if( ! s )
   continue;
  if( ( k++ == 0 ) && refused ) {
   check( s->compute() != Solver::kOK , sn + "LM-cut refuses the task" );
   continue;
   }
  double cost;
  const bool optimal = ( s->compute() == Solver::kOK ) &&
		       ( std::abs( s->get_ub() - opt ) < 1e-9 ) &&
		       ( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
		       p.is_plan( s->get_plan() , & cost ) &&
		       ( std::abs( cost - opt ) < 1e-9 );
  check( optimal , sn + "the optimal plan" );
  if( ! optimal ) {  // the command and the output of the planner, to see
   s->set_log( & std::cout );  // why, by the intLogVerb of fdbsc
   s->compute();
   s->set_log( nullptr );
   }

  // from the state the first operator of the plan reaches, the rest of it
  // costs the rest
  const auto plan = s->get_plan();
  if( ! plan.empty() ) {
   const auto init = p.get_Init();
   auto x = init;
   p.evaluate_axioms( x );
   p.apply_op( plan[ 0 ] , x );
   for( Index v = 0 ; v < x.size() ; ++v )  // derived: back to the default
    if( p.is_derived( v ) )
     x[ v ] = init[ v ];
   const std::vector< int > xi( x.begin() , x.end() );
   p.chg_init( xi , Block::Range( 0 , xi.size() ) );
   const double rest = opt - p.get_Op( plan[ 0 ] ).f_cost;
   check( ( s->compute() == Solver::kOK ) &&
	  ( std::abs( s->get_ub() - rest ) < 1e-9 ) ,
	  sn + "the plan after a change of the initial state" );
   const std::vector< int > ii( init.begin() , init.end() );
   p.chg_init( ii , Block::Range( 0 , ii.size() ) );
   }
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

/// the optimal plan of each PlanningSearchSolver of PSSBSCfg.txt, one per
/// variant: on intMaxThread workers, with the strong stubborn sets or
/// without, with h = 0 (intPSSSCPOrders 0) or the saturated cost
/// partitioning of intPSSSCPOrders orders with intPSSHeur (over projections
/// with 3, Cartesian abstractions with 4, both with 5), at most
/// intPSSCartStates Cartesian abstract states (the default if 0), the
/// landmarks from their facts possibly before them with intPSSCartInit 1,
/// from the initial state with 0, the dead ends of the abstractions not
/// generated with intPSSDeadEnds 1, and the satisficing search of
/// intPSSUBSearch before A*

void test_search( const char * file , double opt )
{
 PlanningBlock p;
 load( p , file );
 const auto slvs = attach( p , "PSSBSCfg.txt" );
 check( ! slvs.empty() , std::string( file ) + ": PSSBSCfg.txt" );
 for( auto slv : slvs ) {
  auto s = dynamic_cast< PlanningSearchSolver * >( slv );
  check( s , std::string( file ) + ": a PlanningSearchSolver" );
  if( ! s )
   continue;
  const auto par = [ s ]( Solver::idx_type i ) {
   return( std::to_string( s->get_int_par( i ) ) );
   };
  using PSS = PlanningSearchSolver;
  const int ubsearch = s->get_int_par( PSS::intPSSUBSearch );
  const std::string sn = std::string( file ) + ", PlanningSearchSolver on " +
                         par( Solver::intMaxThread ) + " workers, " +
                         "intPSSStubborn " + par( PSS::intPSSStubborn ) +
                         ", " + par( PSS::intPSSSCPOrders ) +
                         " SCP orders, intPSSHeur " +
                         par( PSS::intPSSHeur ) + ", " +
                         par( PSS::intPSSCartStates ) +
                         " Cartesian states, intPSSCartInit " +
                         par( PSS::intPSSCartInit ) + ", intPSSDeadEnds " +
                         par( PSS::intPSSDeadEnds ) + ", intPSSUBSearch " +
                         std::to_string( ubsearch ) + ": ";
  double cost;
  check( ( s->compute() == Solver::kOK ) &&
	 ( std::abs( s->get_ub() - opt ) < 1e-9 ) &&
	 ( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
	 p.is_plan( s->get_plan() , & cost ) &&
	 ( std::abs( cost - opt ) < 1e-9 ) , sn + "the optimal plan" );
  // the plan of the satisficing search, if any, is not cheaper than opt
  check( ( ubsearch > 0 ) ? ( s->get_ub_phase_cost() > opt - 1e-9 )
	                  : ( ( s->get_ub_phase_cost() == Inf< double >() ) &&
			      ( s->get_ub_phase_expanded() == 0 ) ) ,
	 sn + "the satisficing search" );
  }
 p.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/

/// the parameters of a row of PSSBSCfg-Max.txt: intMaxThread, intPSSHeur,
/// intPSSMaxSCP and intPSSLPMemo

using MaxKey = std::array< int , 4 >;

/// the states expanded for the optimal plan of cost opt by each
/// PlanningSearchSolver of PSSBSCfg-Max.txt, with no inner Solver and one
/// order of the cost partitionings, by its parameters; -1 if the plan is
/// not optimal

std::map< MaxKey , long > expanded( const char * file , double opt )
{
 using PSS = PlanningSearchSolver;
 std::map< MaxKey , long > e;
 PlanningBlock p;
 load( p , file );
 const auto slvs = attach( p , "PSSBSCfg-Max.txt" );
 check( ! slvs.empty() , std::string( file ) + ": PSSBSCfg-Max.txt" );
 for( auto slv : slvs ) {
  auto s = dynamic_cast< PSS * >( slv );
  check( s , std::string( file ) + ": a PlanningSearchSolver" );
  if( ! s )
   continue;
  double cost;
  const bool ok = ( s->compute() == Solver::kOK ) &&
                  ( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
                  p.is_plan( s->get_plan() , & cost ) &&
                  ( std::abs( cost - opt ) < 1e-9 ) &&
                  ( s->get_lp_memo_hits() == 0 );
  e[ { s->get_int_par( Solver::intMaxThread ) ,
       s->get_int_par( PSS::intPSSHeur ) ,
       s->get_int_par( PSS::intPSSMaxSCP ) ,
       s->get_int_par( PSS::intPSSLPMemo ) } ] =
   ok ? s->get_elapsed_iterations() : -1;
  }
 p.unregister_Solvers( true );
 return( e );
 }

/// intPSSMaxSCP: the cost partitionings of intPSSHeur 3 to 5 maxed with
/// the heuristic of intPSSHeur 0 and 1 (here 0, with no inner Solver) give
/// the optimal plan, on one worker with at most the expansions of the
/// uniform-cost search and of the cost partitionings alone, each a row of
/// PSSBSCfg-Max.txt; the parameters by name, and the wrong intPSSMaxSCP of
/// PSSBSCfg-Bad.txt refused

void test_search_max( const char * file , double opt )
{
 const std::string sn = std::string( file ) + ", PlanningSearchSolver "
                        "with intPSSMaxSCP: ";
 const auto rows = expanded( file , opt );
 // the expansions of the row of these parameters, -2 if there is none
 const auto row = [ & ]( int threads , int heur , int maxscp , int memo ) {
  const auto it = rows.find( { threads , heur , maxscp , memo } );
  return( it == rows.end() ? -2L : it->second );
  };
 const long ucs = row( 1 , 0 , 0 , 0 );
 check( ucs >= 0 , sn + "the uniform-cost search" );
 for( int k : { 3 , 4 , 5 } ) {
  const std::string sk = sn + std::to_string( k ) + ", ";
  const long alone = row( 1 , k , 0 , 0 );
  check( alone >= 0 , sk + "intPSSHeur " + std::to_string( k ) + " alone" );
  for( int heur : { 0 , 1 } ) {
   const long both = row( 1 , heur , k , 100 );
   check( ( both >= 0 ) && ( both <= ucs ) && ( both <= alone ) ,
	  sk + "intPSSHeur " + std::to_string( heur ) + ", the expansions" );
   check( row( 2 , heur , k , 100 ) >= 0 ,
	  sk + "intPSSHeur " + std::to_string( heur ) + " on 2 workers" );
   }
  }

 PlanningSearchSolver s;
 for( auto n : { "intPSSMaxSCP" , "intPSSLPMemo" } )
  check( ( s.int_par_idx2str( s.int_par_str2idx( n ) ) == n ) &&
	 ( s.get_int_par( s.int_par_str2idx( n ) ) == 0 ) ,
	 sn + n + " by name, 0 by default" );

 PlanningBlock p;
 load( p , file );
 const auto bad = attach( p , "PSSBSCfg-Bad.txt" );
 bool thrown = false;
 try {
  if( ! bad.empty() )
   bad.front()->compute();
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , sn + "intPSSMaxSCP 2 refused" );
 p.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/

/// whether the effects of the operators of p and q are the same, their
/// conditions included

bool same_effects( const PlanningBlock & p , const PlanningBlock & q )
{
 if( p.get_NOps() != q.get_NOps() )
  return( false );
 for( Index o = 0 ; o < p.get_NOps() ; ++o ) {
  const auto & a = p.get_Op( o ).f_effect;
  const auto & b = q.get_Op( o ).f_effect;
  if( a.size() != b.size() )
   return( false );
  for( Index k = 0 ; k < a.size() ; ++k )
   if( ( a[ k ].f_var != b[ k ].f_var ) || ( a[ k ].f_pre != b[ k ].f_pre ) ||
       ( a[ k ].f_post != b[ k ].f_post ) ||
       ( a[ k ].f_cond != b[ k ].f_cond ) )
    return( false );
  }
 return( true );
 }

/// whether, in every state reachable in p (extended with axioms), the
/// PlanningSASTask of p has the same initial state, the operators that
/// PlanningBlock::applicable() accepts, the same goal test and the
/// successors of PlanningBlock::apply_op()

bool same_semantics( const PlanningBlock & p )
{
 const PlanningSASTask task( p );
 using Word = PlanningSASTask::Word;
 std::vector< Word > w( std::max< std::size_t >( task.words() , 1 ) );
 auto w2 = w;
 auto s0 = p.get_Init();
 p.evaluate_axioms( s0 );
 std::vector< Index > mine , theirs , x;
 task.initial_state( w.data() );
 task.unpack( w.data() , x );
 if( x != s0 )
  return( false );
 std::set< std::vector< Index > > seen = { s0 };
 std::vector< std::vector< Index > > stack = { s0 };
 std::vector< std::uint32_t > ops;
 while( ! stack.empty() ) {
  const auto s = stack.back();
  stack.pop_back();
  task.pack( s , w.data() );
  task.applicable( w.data() , ops );
  mine.clear();
  for( auto o : ops )
   mine.push_back( task.pb_operator( o ) );
  theirs.clear();
  for( Index o = 0 ; o < p.get_NOps() ; ++o )
   if( p.applicable( o , s ) )
    theirs.push_back( o );
  if( ( mine != theirs ) || ( task.is_goal( w.data() ) != p.is_goal( s ) ) )
   return( false );
  for( auto o : ops ) {
   w2 = w;
   task.apply( o , w2.data() );
   task.unpack( w2.data() , x );
   auto t = s;
   p.apply_op( task.pb_operator( o ) , t );
   if( x != t )
    return( false );
   if( seen.insert( t ).second )
    stack.push_back( std::move( t ) );
   }
  }
 return( true );
 }

/// the conditional effects, on lights.sas (pressing the switch lights the
/// lamp where the robot is) and rotate.sas (each colour copied into the
/// next of three variables, as a turn of a face of a Rubik's cube does): the
/// plans of the given cost and a sequence whose conditions fail, write_sas()
/// and netCDF read back the same, PlanningSASTask and apply_op() agree in
/// every reachable state, the flows of kStatic and kGroups carry the
/// optimal plan, kTimeExpanded and kStar refuse the task, prune_task()
/// skips it, and each PlanningSearchSolver of PSSBSCfg-Cond.txt finds the
/// optimal plan, on lights.sas with the projections of intPSSHeur and
/// intPSSMaxSCP 3 and 5 at most the expansions of h = 0, or with the
/// Cartesian abstractions of intPSSHeur 4 refuses it

void test_conditional_effects( void )
{
 // lights: 1 to the left, 4 press, 0 back, 2 to the right, 4 press; the
 // wrong one presses at the right and in the middle; rotate: 1 unrotates
 // (cost 3), 0 rotates (cost 2) and twice is a plan of cost 4
 const std::vector< Task > tasks = {
  { "lights.sas" , { 1 , 4 , 0 , 2 , 4 } , 7 , { 2 , 4 , 3 , 4 } } ,
  { "rotate.sas" , { 1 } , 3 , { 0 } } ,
  { "rotate.sas" , { 0 , 0 } , 4 , { 1 , 0 } } };

 // the last effect that fires wins: v = 0 , w = 0, the operator o with
 // the conditional effect w = 0 => v := 1 and then the unconditional
 // v := 2 gives v = 2, the operator p with the same two in the other order
 // v = 1; PlanningSASTask leaves out the effect of o that the unconditional
 // one overrides, and keeps that of p after it
 {
  std::istringstream in( "begin_version\n3\nend_version\nbegin_metric\n0\n"
			 "end_metric\n2\nbegin_variable\nv\n-1\n3\na\nb\n"
			 "c\nend_variable\nbegin_variable\nw\n-1\n2\na\nb\n"
			 "end_variable\n0\nbegin_state\n0\n0\nend_state\n"
			 "begin_goal\n1\n0 2\nend_goal\n2\n"
			 "begin_operator\no\n0\n2\n1 1 0 0 -1 1\n0 0 -1 2\n1\n"
			 "end_operator\nbegin_operator\np\n0\n2\n0 0 -1 2\n"
			 "1 1 0 0 -1 1\n1\nend_operator\n0\n" );
  PlanningBlock p;
  p.load( in );
  auto x = p.get_Init() , y = x;
  p.apply_op( 0 , x );
  p.apply_op( 1 , y );
  const PlanningSASTask t( p );
  std::size_t nc0 = 0 , nc1 = 0;
  t.for_each_conditional_effect( 0 , [ & ]( auto , auto , auto ) { ++nc0; } );
  t.for_each_conditional_effect( 1 , [ & ]( auto , auto , auto ) { ++nc1; } );
  check( ( x[ 0 ] == 2 ) && ( y[ 0 ] == 1 ) && ( nc0 == 0 ) &&
	 ( nc1 == 1 ) && same_semantics( p ) &&
	 p.is_plan( { 0 } ) && ( ! p.is_plan( { 1 } ) ) ,
	 "conditional effects: the last effect that fires wins" );
  }

 for( const auto & task : tasks ) {
  const std::string name = std::string( task.f_file ) +
                           ", conditional effects: ";
  PlanningBlock p;
  load( p , task.f_file );
  check( p.has_conditional_effects() , name + "has_conditional_effects()" );
  double cost = -1;
  check( p.is_plan( task.f_plan , & cost ) &&
	 ( std::abs( cost - task.f_cost ) < 1e-9 ) , name + "the plan" );
  check( ! p.is_plan( task.f_wrong ) , name + "a sequence that is not a "
	 "plan" );

  // write_sas() and load(), serialize() and deserialize()
  {
   std::ostringstream os;
   p.write_sas( os );
   std::istringstream is( os.str() );
   PlanningBlock q;
   q.load( is );
   check( q.has_conditional_effects() && same_effects( p , q ) ,
	  name + "write_sas() read back" );
   }
  {
   const auto file = std::filesystem::temp_directory_path() / "pbcond.nc4";
   {
    netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
    auto g = f.addGroup( "Block_0" );
    p.serialize( g );
    }
   {
    netCDF::NcFile f( file.string() , netCDF::NcFile::read );
    PlanningBlock q;
    q.deserialize( f.getGroup( "Block_0" ) );
    check( q.has_conditional_effects() && same_effects( p , q ) ,
	   name + "netCDF round trip" );
    }
   std::filesystem::remove( file );
   }

  check( same_semantics( p ) , name + "PlanningSASTask and apply_op()" );

  // the flows with no time index carry the plan, the timed ones refuse
  for( int st : { PlanningBlock::kStatic , PlanningBlock::kGroups } ) {
   const std::string sn = name + struct_name( st ) + ": ";
   PlanningBlock q;
   load( q , task.f_file );
   SimpleConfiguration< std::pair< int , double > > sc( { st ,
							  task.f_cost } );
   q.set_structure( & sc );
   q.generate_abstract_variables();
   q.generate_abstract_constraints();
   q.generate_objective();
   q.set_plan_solution( task.f_plan );
   check( q.is_feasible( true ) , sn + "the plan is feasible" );
   check( std::abs( operator_cost( q ) - task.f_cost ) < 1e-9 ,
	  sn + "the value of the Objective" );
   auto & x = q.get_x( task.f_plan.front() );
   x.set_value( x.get_value() - 1 );
   check( ! q.is_feasible( true ) , sn + "one use less is infeasible" );
   }
  for( int st : { PlanningBlock::kTimeExpanded , PlanningBlock::kStar } ) {
   PlanningBlock q;
   load( q , task.f_file );
   SimpleConfiguration< std::pair< int , double > > sc( { st , 4 } );
   bool thrown = false;
   try {
    q.set_structure( & sc );
    }
   catch( std::invalid_argument & ) {
    thrown = true;
    }
   check( thrown , name + struct_name( st ) + " refused" );
   }

  // h^2 is skipped, and nothing is pruned
  {
   PlanningBlock q;
   load( q , task.f_file );
   check( ( q.prune_task() == PlanningH2::kSkipped ) &&
	  ( q.get_NOps() == p.get_NOps() ) && q.get_pruned_ops().empty() ,
	  name + "prune_task() skipped" );
   }
  }

 // the searches, from lights.sas and rotate.sas
 using PSS = PlanningSearchSolver;
 for( const auto & [ file , opt ] : { std::pair( "lights.sas" , 7.0 ) ,
				      std::pair( "rotate.sas" , 3.0 ) } ) {
  PlanningBlock p;
  load( p , file );
  const auto slvs = attach( p , "PSSBSCfg-Cond.txt" );
  check( ! slvs.empty() , std::string( file ) + ": PSSBSCfg-Cond.txt" );
  long ucs = -1;
  for( auto slv : slvs ) {
   auto s = dynamic_cast< PSS * >( slv );
   if( ! s )
    continue;
   const auto par = [ s ]( Solver::idx_type i ) {
    return( std::to_string( s->get_int_par( i ) ) );
    };
   const int heur = s->get_int_par( PSS::intPSSHeur );
   const int maxscp = s->get_int_par( PSS::intPSSMaxSCP );
   const std::string sn = std::string( file ) + ", PlanningSearchSolver on " +
                          par( Solver::intMaxThread ) + " workers, " +
                          "intPSSStubborn " + par( PSS::intPSSStubborn ) +
                          ", intPSSHeur " + par( PSS::intPSSHeur ) +
                          ", intPSSMaxSCP " + par( PSS::intPSSMaxSCP ) +
                          ", intPSSUBSearch " + par( PSS::intPSSUBSearch ) +
                          ": ";
   if( ( heur == 4 ) || ( maxscp == 4 ) ) {
    bool thrown = false;
    try {
     s->compute();
     }
    catch( std::invalid_argument & ) {
     thrown = true;
     }
    check( thrown , sn + "refused" );
    continue;
    }
   double cost;
   check( ( s->compute() == Solver::kOK ) &&
	  ( std::abs( s->get_lb() - opt ) < 1e-9 ) &&
	  p.is_plan( s->get_plan() , & cost ) &&
	  ( std::abs( cost - opt ) < 1e-9 ) , sn + "the optimal plan" );
   // the expansions of A* with h = 0, the first row, bound those of the
   // projections on lights.sas
   const bool scp = ( heur >= 3 ) || ( maxscp > 0 );
   if( ucs < 0 )
    ucs = s->get_elapsed_iterations();
   else
    if( scp && ( std::string( file ) == "lights.sas" ) )
     check( s->get_elapsed_iterations() <= ucs ,
	    sn + "at most the expansions of h = 0" );
   }
  p.unregister_Solvers( true );
  }
 }

/*--------------------------------------------------------------------------*/

/// whether the layers and the axioms of p and q are the same

bool same_axioms( const PlanningBlock & p , const PlanningBlock & q )
{
 if( ( p.get_NVars() != q.get_NVars() ) ||
     ( p.get_axioms().size() != q.get_axioms().size() ) )
  return( false );
 for( Index v = 0 ; v < p.get_NVars() ; ++v )
  if( p.get_layer( v ) != q.get_layer( v ) )
   return( false );
 for( Index k = 0 ; k < p.get_axioms().size() ; ++k ) {
  const auto & a = p.get_axioms()[ k ];
  const auto & b = q.get_axioms()[ k ];
  if( ( a.f_var != b.f_var ) || ( a.f_value != b.f_value ) ||
      ( a.f_body != b.f_body ) )
   return( false );
  }
 return( true );
 }

/// the axioms, on derived.sas: a robot goes from p0 to p2 through p1, where
/// the door opens (the derived open, of layer 0) if it holds the key; the
/// goal asks the derived ok, of layer 0 too, true if the door opens, and
/// the robot passes from p1 to p2 by the door if it opens or sneaks if it
/// is closed (the derived closed, of layer 1, true if open is not, by
/// negation by failure); the key costs 2 at p0 and 1 at p2. The plans of
/// the given cost and the sequences that are not, write_sas() and netCDF
/// read back the same, PlanningSASTask and apply_op() agree in every
/// reachable state, the flows of kStatic and kGroups carry the optimal
/// plan, kTimeExpanded and kStar refuse the task, prune_task() skips it,
/// chg_init() refuses a derived variable, and each PlanningSearchSolver of
/// PSSBSCfg-Axioms.txt finds the optimal plan; on a task written here,
/// whose conditional effect asks a derived variable, the saturated cost
/// partitionings refuse it

void test_axioms( void )
{
 // 0 to p1, 3 sneaks to p2, 5 takes the key there (cost 3); 4 takes the
 // key at p0, 0 to p1, 2 passes by the door (cost 4); sneaking with the key
 // and stopping at p2 without it are not plans
 const std::vector< Task > tasks = {
  { "derived.sas" , { 0 , 3 , 5 } , 3 , { 0 , 3 } } ,
  { "derived.sas" , { 4 , 0 , 2 } , 4 , { 4 , 0 , 3 } } };
 const double opt = 3;

 for( const auto & task : tasks ) {
  const std::string name = std::string( task.f_file ) + ", axioms: ";
  PlanningBlock p;
  load( p , task.f_file );
  check( p.has_axioms() && ( p.get_axioms().size() == 3 ) &&
	 ( p.get_layer( 0 ) == -1 ) && ( p.get_layer( 1 ) == 0 ) &&
	 ( p.get_layer( 2 ) == -1 ) && ( p.get_layer( 3 ) == 0 ) &&
	 ( p.get_layer( 4 ) == 1 ) && p.is_derived( 4 ) &&
	 ( ! p.is_derived( 2 ) ) && p.asks_derived() , name + "the layers" );
  auto s0 = p.get_Init();
  p.evaluate_axioms( s0 );
  check( ( s0 == std::vector< Index >{ 0 , 0 , 0 , 1 , 1 } ) &&
	 ( p.get_Init() == std::vector< Index >{ 0 , 0 , 0 , 1 , 0 } ) ,
	 name + "the extended initial state" );
  double cost = -1;
  check( p.is_plan( task.f_plan , & cost ) &&
	 ( std::abs( cost - task.f_cost ) < 1e-9 ) , name + "the plan" );
  check( ! p.is_plan( task.f_wrong ) , name + "a sequence that is not a "
	 "plan" );

  // write_sas() and load(), serialize() and deserialize()
  {
   std::ostringstream os;
   p.write_sas( os );
   std::istringstream is( os.str() );
   PlanningBlock q;
   q.load( is );
   check( same_axioms( p , q ) && same_effects( p , q ) &&
	  ( q.get_Init() == p.get_Init() ) &&
	  ( q.get_Goal() == p.get_Goal() ) ,
	  name + "write_sas() read back" );
   }
  {
   const auto file = std::filesystem::temp_directory_path() / "pbax.nc4";
   {
    netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
    auto g = f.addGroup( "Block_0" );
    p.serialize( g );
    }
   {
    netCDF::NcFile f( file.string() , netCDF::NcFile::read );
    PlanningBlock q;
    q.deserialize( f.getGroup( "Block_0" ) );
    check( same_axioms( p , q ) && same_effects( p , q ) &&
	   ( q.get_Init() == p.get_Init() ) ,
	   name + "netCDF round trip" );
    }
   std::filesystem::remove( file );
   }

  check( same_semantics( p ) , name + "PlanningSASTask and apply_op()" );

  // the flows with no time index carry the plan, the timed ones refuse
  for( int st : { PlanningBlock::kStatic , PlanningBlock::kGroups } ) {
   const std::string sn = name + struct_name( st ) + ": ";
   PlanningBlock q;
   load( q , task.f_file );
   SimpleConfiguration< std::pair< int , double > > sc( { st ,
							  task.f_cost } );
   q.set_structure( & sc );
   q.generate_abstract_variables();
   q.generate_abstract_constraints();
   q.generate_objective();
   q.set_plan_solution( task.f_plan );
   check( q.is_feasible( true ) , sn + "the plan is feasible" );
   check( std::abs( operator_cost( q ) - task.f_cost ) < 1e-9 ,
	  sn + "the value of the Objective" );
   auto & x = q.get_x( task.f_plan.front() );
   x.set_value( x.get_value() - 1 );
   check( ! q.is_feasible( true ) , sn + "one use less is infeasible" );
   }
  for( int st : { PlanningBlock::kTimeExpanded , PlanningBlock::kStar } ) {
   PlanningBlock q;
   load( q , task.f_file );
   SimpleConfiguration< std::pair< int , double > > sc( { st , 4 } );
   bool thrown = false;
   try {
    q.set_structure( & sc );
    }
   catch( std::invalid_argument & ) {
    thrown = true;
    }
   check( thrown , name + struct_name( st ) + " refused" );
   }

  // h^2 is skipped, and nothing is pruned
  {
   PlanningBlock q;
   load( q , task.f_file );
   check( ( q.prune_task() == PlanningH2::kSkipped ) &&
	  ( q.get_NOps() == p.get_NOps() ) && q.get_pruned_ops().empty() ,
	  name + "prune_task() skipped" );
   }
  }

 // chg_init(): the default of a derived variable changes nothing, another
 // value throws, a primary variable changes
 {
  PlanningBlock p;
  load( p , "derived.sas" );
  p.chg_init( std::vector< int >{ 0 } , Block::Range( 4 , 5 ) );
  bool thrown = false;
  try {
   p.chg_init( std::vector< int >{ 1 } , Block::Range( 4 , 5 ) );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  p.chg_init( std::vector< int >{ 1 } , Block::Range( 2 , 3 ) );
  auto s = p.get_Init();
  p.evaluate_axioms( s );
  check( thrown && ( s == std::vector< Index >{ 0 , 1 , 1 , 0 , 0 } ) ,
	 "derived.sas, axioms: chg_init()" );
  }

 // the searches
 using PSS = PlanningSearchSolver;
 const auto search = [ & ]( PlanningBlock & p , const std::string & name ,
			    double best , bool refuse_scp ) {
  const auto slvs = attach( p , "PSSBSCfg-Axioms.txt" );
  check( ! slvs.empty() , name + ": PSSBSCfg-Axioms.txt" );
  for( auto slv : slvs ) {
   auto s = dynamic_cast< PSS * >( slv );
   if( ! s )
    continue;
   const auto par = [ s ]( Solver::idx_type i ) {
    return( std::to_string( s->get_int_par( i ) ) );
    };
   const std::string sn = name + ", PlanningSearchSolver on " +
                          par( Solver::intMaxThread ) + " workers, " +
                          "intPSSStubborn " + par( PSS::intPSSStubborn ) +
                          ", intPSSHeur " + par( PSS::intPSSHeur ) +
                          ", intPSSMaxSCP " + par( PSS::intPSSMaxSCP ) +
                          ", intPSSUBSearch " + par( PSS::intPSSUBSearch ) +
                          ": ";
   if( refuse_scp && ( ( s->get_int_par( PSS::intPSSHeur ) >= 3 ) ||
		       ( s->get_int_par( PSS::intPSSMaxSCP ) > 0 ) ) ) {
    bool thrown = false;
    try {
     s->compute();
     }
    catch( std::invalid_argument & ) {
     thrown = true;
     }
    check( thrown , sn + "refused" );
    continue;
    }
   double cost;
   check( ( s->compute() == Solver::kOK ) &&
	  ( std::abs( s->get_lb() - best ) < 1e-9 ) &&
	  p.is_plan( s->get_plan() , & cost ) &&
	  ( std::abs( cost - best ) < 1e-9 ) , sn + "the optimal plan" );
   }
  p.unregister_Solvers( true );
  };
 {
  PlanningBlock p;
  load( p , "derived.sas" );
  search( p , "derived.sas" , opt , false );
  }

 // v := 1 by o, and w := 1 by p if the derived d, true if v = 1, is: the
 // plan o, p of cost 2; the condition of p on d, which an abstraction of the
 // primary variables cannot read, makes the cost partitionings refuse it
 {
  std::istringstream in( "begin_version\n3\nend_version\nbegin_metric\n1\n"
			 "end_metric\n3\nbegin_variable\nv\n-1\n2\na\nb\n"
			 "end_variable\nbegin_variable\nd\n0\n2\na\nb\n"
			 "end_variable\nbegin_variable\nw\n-1\n2\na\nb\n"
			 "end_variable\n0\nbegin_state\n0\n0\n0\nend_state\n"
			 "begin_goal\n1\n2 1\nend_goal\n2\n"
			 "begin_operator\no\n0\n1\n0 0 -1 1\n1\nend_operator\n"
			 "begin_operator\np\n0\n1\n1 1 1 2 -1 1\n1\n"
			 "end_operator\n1\nbegin_rule\n1\n0 1\n1 0 1\n"
			 "end_rule\n" );
  PlanningBlock p;
  p.load( in );
  check( p.is_plan( { 0 , 1 } ) && ( ! p.is_plan( { 1 } ) ) &&
	 same_semantics( p ) , "axioms: a derived condition" );
  search( p , "a derived condition" , 2 , true );
  }

 // the derived d, true if v = 0, holds in the extended initial state but
 // not in get_Init(): the conditional effect w := 1 if d = 1 of p fires at
 // once, and set_plan_solution() follows the plan p in the extended
 // states, in kStatic and in kGroups
 const char * dinit = "begin_version\n3\nend_version\nbegin_metric\n1\n"
  "end_metric\n3\nbegin_variable\nv\n-1\n2\na\nb\nend_variable\n"
  "begin_variable\nd\n0\n2\na\nb\nend_variable\nbegin_variable\nw\n-1\n"
  "2\na\nb\nend_variable\n0\nbegin_state\n0\n0\n0\nend_state\n"
  "begin_goal\n1\n2 1\nend_goal\n2\nbegin_operator\no\n0\n1\n0 0 -1 1\n"
  "1\nend_operator\nbegin_operator\np\n0\n1\n1 1 1 2 -1 1\n1\n"
  "end_operator\n1\nbegin_rule\n1\n0 0\n1 0 1\nend_rule\n";
 for( int st : { PlanningBlock::kStatic , PlanningBlock::kGroups } ) {
  const std::string sn = std::string( "axioms, a derived variable true at "
				      "the start, " ) + struct_name( st ) +
                         ": ";
  std::istringstream in( dinit );
  PlanningBlock q;
  q.load( in );
  check( q.is_plan( { 1 } ) && ( ! q.is_plan( { 0 , 1 } ) ) &&
	 same_semantics( q ) , sn + "the plan" );
  SimpleConfiguration< std::pair< int , double > > sc( { st , 1 } );
  q.set_structure( & sc );
  q.generate_abstract_variables();
  q.generate_abstract_constraints();
  q.generate_objective();
  q.set_plan_solution( { 1 } );
  check( q.is_feasible( true ) &&
	 ( std::abs( operator_cost( q ) - 1 ) < 1e-9 ) ,
	 sn + "set_plan_solution()" );
  }

 // the rules with an empty body, whose netCDF has NumAxioms and no
 // NumAxiomConds: d is always true
 {
  std::istringstream in( "begin_version\n3\nend_version\nbegin_metric\n0\n"
			 "end_metric\n2\nbegin_variable\nv\n-1\n2\na\nb\n"
			 "end_variable\nbegin_variable\nd\n0\n2\na\nb\n"
			 "end_variable\n0\nbegin_state\n0\n0\nend_state\n"
			 "begin_goal\n1\n1 1\nend_goal\n1\nbegin_operator\n"
			 "o\n0\n1\n0 0 -1 1\n1\nend_operator\n1\n"
			 "begin_rule\n0\n1 0 1\nend_rule\n" );
  PlanningBlock p;
  p.load( in );
  const auto file = std::filesystem::temp_directory_path() / "pbax0.nc4";
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
   auto g = f.addGroup( "Block_0" );
   p.serialize( g );
   }
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::read );
   auto g = f.getGroup( "Block_0" );
   PlanningBlock q;
   q.deserialize( g );
   check( g.getDim( "NumAxiomConds" ).isNull() && same_axioms( p , q ) &&
	  q.get_axioms()[ 0 ].f_body.empty() && q.is_plan( {} ) ,
	  "axioms with empty bodies: netCDF round trip" );
   }
  std::filesystem::remove( file );
  }
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the BlockSolverConfig of FastDownwardSolver, if given, for its test
 const std::string fdbsc = ( argc > 1 ) ? argv[ 1 ] : "";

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
  test_lmcut();
  test_dual_tables();
  test_tables_search();
  test_h2();
  test_landmark_rows();
  test_transport_rows();
  test_config_options();
  test_landmarks( "gripper.sas" );
  test_landmarks( "line.sas" );
  test_relaxation( "gripper.sas" , 7 );
  test_relaxation( "line.sas" , 3 );
  test_fast_downward( "gripper.sas" , 7 , fdbsc );
  test_fast_downward( "line.sas" , 3 , fdbsc );
  test_search( "gripper.sas" , 7 );
  test_search( "line.sas" , 3 );
  test_search_max( "gripper.sas" , 7 );
  test_search_max( "line.sas" , 3 );
  test_conditional_effects();
  test_landmarks( "lights.sas" );
  test_landmarks( "rotate.sas" );
  test_fast_downward( "lights.sas" , 7 , fdbsc );
  test_fast_downward( "rotate.sas" , 3 , fdbsc );
  test_axioms();
  test_landmarks( "derived.sas" );
  test_relaxation( "derived.sas" , 3 );
  test_fast_downward( "derived.sas" , 3 , fdbsc );
  }
 catch( std::exception & e ) {
  check( false , std::string( "the Modification: exception " ) + e.what() );
  }

 // the relaxations with the options of the structure, by a :MILPSolver
 f_fail += test_relaxations();

 // the axioms that are refused: a rule on a primary variable, one whose
 // default is not the initial value, one that gives the default, one whose
 // body asks a derived variable of its layer at the default, one whose
 // body asks a derived variable of a higher layer, and an effect on a
 // derived variable; v is primary, d and e derived of layer 0, f of 1
 struct Bad {
  const char * f_rule;
  const char * f_effect;
  const char * f_what;
  };
 for( const auto & bad : {
	Bad{ "1\n0 1\n0 0 1" , "0 0 -1 1" , "a rule on a primary variable" } ,
	Bad{ "1\n0 1\n1 1 0" , "0 0 -1 1" , "a rule whose default is not the "
	     "initial value" } ,
	Bad{ "1\n0 1\n1 0 0" , "0 0 -1 1" , "a rule that gives the default" } ,
	Bad{ "1\n2 0\n1 0 1" , "0 0 -1 1" , "a body at the default of its "
	     "layer" } ,
	Bad{ "1\n3 1\n1 0 1" , "0 0 -1 1" , "a body of a higher layer" } ,
	Bad{ "1\n0 1\n1 0 1" , "0 1 -1 1" , "an effect on a derived "
	     "variable" } } ) {
  std::istringstream in( std::string( "begin_version\n3\nend_version\n"
	"begin_metric\n0\nend_metric\n4\nbegin_variable\nv\n-1\n2\na\nb\n"
	"end_variable\nbegin_variable\nd\n0\n2\na\nb\nend_variable\n"
	"begin_variable\ne\n0\n2\na\nb\nend_variable\nbegin_variable\nf\n1\n"
	"2\na\nb\nend_variable\n0\nbegin_state\n0\n0\n0\n0\nend_state\n"
	"begin_goal\n1\n0 1\nend_goal\n1\nbegin_operator\no\n0\n"
	"1\n" ) + bad.f_effect + "\n1\nend_operator\n1\nbegin_rule\n" +
	bad.f_rule + "\nend_rule\n" );
  PlanningBlock pb;
  bool thrown = false;
  try {
   pb.load( in );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , std::string( bad.f_what ) + " is refused" );
  }

 // a prevail condition on the variable of a conditional effect is refused:
 // the operator o requires v = 0 and sets v := 1 if w = 0
 {
  std::istringstream in( "begin_version\n3\nend_version\nbegin_metric\n0\n"
			 "end_metric\n2\nbegin_variable\nv\n-1\n2\na\nb\n"
			 "end_variable\nbegin_variable\nw\n-1\n2\na\nb\n"
			 "end_variable\n0\nbegin_state\n0\n0\nend_state\n"
			 "begin_goal\n1\n0 1\nend_goal\n1\n"
			 "begin_operator\no\n1\n0 0\n1\n1 1 0 0 -1 1\n1\n"
			 "end_operator\n0\n" );
  PlanningBlock pb;
  bool thrown = false;
  try {
   pb.load( in );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "a prevail condition on a conditional effect is refused" );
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
