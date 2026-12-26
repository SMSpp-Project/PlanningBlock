/*--------------------------------------------------------------------------*/
/*----------------------- File FastDownwardSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the class FastDownwardSolver.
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
#include <random>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "FastDownwardSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

namespace fs = std::filesystem;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register FastDownwardSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( FastDownwardSolver );

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a string between double quotes for the shell (that of POSIX, and
/// cmd.exe on Windows); the paths are given with / [see path_arg()], so
/// that no \ needs escaping, which cmd.exe would not undo
std::string quoted( const std::string & s )
{
 return( "\"" + s + "\"" );
 }

/// a path between double quotes for the shell, with / as separator
std::string path_arg( const fs::path & p )
{
 return( quoted( p.generic_string() ) );
 }

/// true if the file holds the line
bool has_line( const fs::path & file , const std::string & text )
{
 std::ifstream in( file );
 std::string line;
 while( std::getline( in , line ) )
  if( line.find( text ) != std::string::npos )
   return( true );
 return( false );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF FastDownwardSolver -----------------------*/
/*--------------------------------------------------------------------------*/

void FastDownwardSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;
 Solver::set_Block( block );
 f_pb = dynamic_cast< PlanningBlock * >( block );
 if( block && ( ! f_pb ) )
  throw( std::invalid_argument( "FastDownwardSolver::set_Block: the Block "
				"is not a PlanningBlock" ) );
 v_plan.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();
 }

/*--------------------------------------------------------------------------*/
/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/
/*--------------------------------------------------------------------------*/

void FastDownwardSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intLogVerb ):   f_logverb = value; return;
  case( intFDOptimal ): f_optimal = value; return;
  default: Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void FastDownwardSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ): f_maxtime = value; return;
  case( dblFDScale ):
   if( ! ( value > 0 ) )
    throw( std::invalid_argument( "FastDownwardSolver::set_par: "
				  "dblFDScale must be positive" ) );
   f_scale = value;
   return;
  default: Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void FastDownwardSolver::set_par( idx_type par , std::string && value )
{
 switch( par ) {
  case( strFDPython ):  f_python = std::move( value ); return;
  case( strFDDriver ):  f_driver = std::move( value ); return;
  case( strFDSearch ):  f_search = std::move( value ); return;
  case( strFDOptions ): f_options = std::move( value ); return;
  default: Solver::set_par( par , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

int FastDownwardSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intFDOptimal )
  return( 1 );
 return( Solver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double FastDownwardSolver::get_dflt_dbl_par( idx_type par ) const
{
 if( par == dblFDScale )
  return( 1 );
 return( Solver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FastDownwardSolver::get_dflt_str_par( idx_type par )
 const
{
 static const std::array< std::string , 4 > dflt = {
  "" , "fast-downward.py" , "astar(lmcut())" , "" };
 if( ( par >= strFDPython ) && ( par < strLastAlgParFDS ) )
  return( dflt[ par - strFDPython ] );
 return( Solver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int FastDownwardSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intLogVerb ):   return( f_logverb );
  case( intFDOptimal ): return( f_optimal );
  default: return( Solver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double FastDownwardSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ): return( f_maxtime );
  case( dblFDScale ): return( f_scale );
  default: return( Solver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::string & FastDownwardSolver::get_str_par( idx_type par ) const
{
 switch( par ) {
  case( strFDPython ):  return( f_python );
  case( strFDDriver ):  return( f_driver );
  case( strFDSearch ):  return( f_search );
  case( strFDOptions ): return( f_options );
  default: return( Solver::get_str_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FastDownwardSolver::int_par_str2idx(
					    const std::string & name ) const
{
 if( name == "intFDOptimal" )
  return( intFDOptimal );
 return( Solver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FastDownwardSolver::int_par_idx2str( idx_type idx ) const
{
 static const std::string name = "intFDOptimal";
 if( idx == intFDOptimal )
  return( name );
 return( Solver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FastDownwardSolver::dbl_par_str2idx(
					    const std::string & name ) const
{
 if( name == "dblFDScale" )
  return( dblFDScale );
 return( Solver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FastDownwardSolver::dbl_par_idx2str( idx_type idx ) const
{
 static const std::string name = "dblFDScale";
 if( idx == dblFDScale )
  return( name );
 return( Solver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FastDownwardSolver::str_par_str2idx(
					    const std::string & name ) const
{
 static const std::array< std::string , 4 > names = {
  "strFDPython" , "strFDDriver" , "strFDSearch" , "strFDOptions" };
 for( idx_type i = 0 ; i < names.size() ; ++i )
  if( name == names[ i ] )
   return( strFDPython + i );
 return( Solver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FastDownwardSolver::str_par_idx2str( idx_type idx ) const
{
 static const std::array< std::string , 4 > names = {
  "strFDPython" , "strFDDriver" , "strFDSearch" , "strFDOptions" };
 if( ( idx >= strFDPython ) && ( idx < strLastAlgParFDS ) )
  return( names[ idx - strFDPython ] );
 return( Solver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int FastDownwardSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 static const std::string _prfx = "FastDownwardSolver::compute: ";
 static std::atomic< unsigned > count = 0;

 if( ! f_pb )
  throw( std::logic_error( _prfx + "no PlanningBlock" ) );

 // the PlanningBlock is only read here (in the task given to the planner
 // and in the costs of the plan), hence it is read_lock()-ed for the whole
 // call, unless the identity of this Solver owns it already, and given back
 // however this method is left: one that cannot be locked is reported by
 // the return value
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( kBlockLocked );

 v_plan.clear();
 f_lb = -Inf< OFValue >();
 f_ub = Inf< OFValue >();

 // a directory of its own, so that several Solver may run at once
 const auto dir = fs::temp_directory_path() /
                  ( "fdsolver-" + std::to_string( std::random_device()() ) +
		    "-" + std::to_string( count++ ) );
 fs::create_directories( dir );
 const auto clean = [ & ]( void ) {
  std::error_code ec;
  fs::remove_all( dir , ec );
  };

 int status = kError;
 try {
  {
   std::ofstream out( dir / "output.sas" );
   f_pb->write_sas( out , f_scale );
   }

  // no cd into the directory (cmd.exe does not change the drive by it):
  // the task, the plan and the log are given by their absolute paths
  const auto log = dir / "log.txt";
  const auto run = [ & ]( bool limit ) {
   std::ostringstream cmd;
   if( ! f_python.empty() )
    cmd << f_python << " ";
   cmd << path_arg( f_driver ) << " --plan-file "
       << path_arg( dir / "sas_plan" );
   if( limit )
    cmd << " --overall-time-limit "
	<< std::max( 1L , std::lround( std::ceil( f_maxtime ) ) ) << "s";
   if( ! f_options.empty() )
    cmd << " " << f_options;
   cmd << " " << path_arg( dir / "output.sas" ) << " --search "
       << quoted( f_search ) << " > " << path_arg( log ) << " 2>&1";

   // the outcome is read from the log, the return code only reported
   const int rc = std::system( cmd.str().c_str() );

   if( f_log && ( f_logverb > 0 ) ) {
    std::ifstream lg( log );
    *f_log << cmd.str() << std::endl << "return code " << rc << std::endl
	   << lg.rdbuf() << std::endl;
    }
   };

  // where the driver cannot limit the time (on Windows), it is run again
  // with no limit
  run( f_maxtime < Inf< double >() );
  if( has_line( log , "Setting time limits is not supported" ) )
   run( false );

  // the outcome from the messages of the search, the same on any system
  if( has_line( log , "Solution found." ) ) {
   std::ifstream pl( dir / "sas_plan" );
   std::string line;
   double cost = 0;
   while( std::getline( pl , line ) ) {
    if( ( line.size() < 3 ) || ( line[ 0 ] != '(' ) || ( line[ 1 ] != 'o' ) )
     continue;
    const auto o = Block::Index( std::stoul( line.substr( 2 ) ) );
    if( o >= f_pb->get_NOps() )
     throw( std::logic_error( _prfx + "wrong operator in the plan" ) );
    v_plan.push_back( o );
    cost += f_pb->get_Op( o ).f_cost;
    }
   f_ub = cost;
   if( f_optimal )
    f_lb = cost;
   status = kOK;
   }
  else
   if( has_line( log , "Task is provably unsolvable." ) )
    status = kInfeasible;
   else
    if( has_line( log , "Time limit has been reached." ) ||
	has_line( log , "Time limit reached." ) )
     status = kStopTime;
  }
 catch( ... ) {
  clean();
  throw;
  }

 clean();
 return( status );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void FastDownwardSolver::get_var_solution( Configuration * )
{
 if( f_pb && ( f_ub < Inf< OFValue >() ) &&
     ( f_pb->get_structure_type() != PlanningBlock::kNoStructure ) )
  f_pb->set_plan_solution( v_plan );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File FastDownwardSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
