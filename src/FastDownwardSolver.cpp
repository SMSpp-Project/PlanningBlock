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
#include <chrono>
#include <random>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <thread>

// Boost.Process 1 from its v1 directory [see the shim in CMakeLists.txt for
// a Boost older than 1.86], on the std::filesystem from Boost 1.80, where
// the build defines BOOST_PROCESS_USE_STD_FS, and on the compiled
// Boost.Filesystem before [see CMakeLists.txt]
#include <boost/process/v1/args.hpp>
#include <boost/process/v1/child.hpp>
#include <boost/process/v1/exe.hpp>
#include <boost/process/v1/group.hpp>
#include <boost/process/v1/io.hpp>
#include <boost/process/v1/search_path.hpp>

#include "FastDownwardSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

namespace fs = std::filesystem;
namespace bp = boost::process::v1;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register FastDownwardSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( FastDownwardSolver );

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the path of the executable \p file, looked for on the PATH if it has no
/// directory, empty if it is not found or not executable
fs::path resolve( const std::string & file )
{
 fs::path exe( file );
 if( ! exe.has_parent_path() )
  try { exe = bp::search_path( file ).string(); }
  catch( ... ) { return( fs::path() ); }
 if( exe.empty() )
  return( fs::path() );

 std::error_code ec;
 const auto st = fs::status( exe , ec );
 const auto x = fs::perms::owner_exec | fs::perms::group_exec |
                fs::perms::others_exec;
 if( ec || ( ! fs::is_regular_file( st ) ) ||
     ( ( st.permissions() & x ) == fs::perms::none ) )
  return( fs::path() );
 return( exe );
 }

/// the words of \p s separated by white space, each one an argument
std::vector< std::string > words( const std::string & s )
{
 std::istringstream in( s );
 std::vector< std::string > w;
 for( std::string t ; in >> t ; )
  w.push_back( t );
 return( w );
 }

/// runs the executable \p exe with the arguments \p args, with no shell in
/// between, its standard output and error written into \p log; the process
/// is terminated, with all those it has started, if it runs for \p maxtime
/// seconds; returns its exit code if it ended by itself, -1 if it could not
/// be started, and -2 if it was terminated
int run_process( const fs::path & exe ,
		 const std::vector< std::string > & args ,
		 const fs::path & log , double maxtime )
{
 if( exe.empty() )
  return( -1 );

 // the process in a group of its own, i.e., a process group or a job
 // object, so that the time limit terminates the whole tree of processes
 // it starts (the driver runs the translator and the search as children)
 bp::group grp;
 bp::child child;
 const auto start = std::chrono::steady_clock::now();
 try {
  child = bp::child( bp::exe = exe.string() , bp::args = args ,
		     ( bp::std_out & bp::std_err ) > log.string() , grp );
  }
 catch( ... ) {  // the process could not be started
  return( -1 );
  }

 for( ; ; ) {
  std::error_code ec;
  if( ( ! child.running( ec ) ) || ec )  // ended by itself, or no more
   break;                                // to be waited for
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - start;
  if( el.count() >= maxtime ) {  // the time limit is reached
   grp.terminate( ec );
   child.wait( ec );
   return( -2 );
   }
  std::this_thread::sleep_for( std::chrono::milliseconds( 10 ) );
  }

 return( child.exit_code() );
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

  // the driver is run with no shell in between, each option one argument
  // of it, and the task, the plan and the log given by their absolute
  // paths; with an interpreter the driver is its first argument
  const auto log = dir / "log.txt";
  const auto python = f_python.empty() ? fs::path() : resolve( f_python );
  auto driver = resolve( f_driver );
  if( driver.empty() )  // the interpreter may find it where it is run
   driver = f_driver;
  const fs::path exe = f_python.empty() ? driver : python;
  bool stopped = false;
  const auto run = [ & ]( bool limit ) {
   std::vector< std::string > args;
   if( ! f_python.empty() )
    args.push_back( driver.string() );
   args.insert( args.end() ,
		{ "--plan-file" , ( dir / "sas_plan" ).string() } );
   if( limit ) {
    args.push_back( "--overall-time-limit" );
    args.push_back( std::to_string( std::max( 1L , std::lround(
				     std::ceil( f_maxtime ) ) ) ) + "s" );
    }
   for( auto & w : words( f_options ) )
    args.push_back( std::move( w ) );
   args.insert( args.end() , { ( dir / "output.sas" ).string() , "--search" ,
			       f_search } );

   // the driver stops at its time limit by itself, and the whole group of
   // its processes is terminated a grace period after it, or at the time
   // limit where the driver has none
   const double grace = limit ? 10 : 0;
   const int rc = run_process( exe , args , log , f_maxtime + grace );
   stopped = ( rc == -2 );

   // the outcome is read from the log, the return code only reported
   if( f_log && ( f_logverb > 0 ) ) {
    *f_log << exe.string();
    for( const auto & a : args )
     *f_log << " [" << a << "]";
    *f_log << std::endl << "return code " << rc
	   << ( rc == -1 ? " (not started)" : rc == -2 ? " (terminated)" : "" )
	   << std::endl;
    std::ifstream lg( log );
    if( lg.is_open() )
     *f_log << lg.rdbuf() << std::endl;
    }
   };

  // where the driver cannot limit the time (on Windows), it is run again
  // with no limit, and only terminated at it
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
    if( stopped || has_line( log , "Time limit has been reached." ) ||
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
