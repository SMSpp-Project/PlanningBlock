/*--------------------------------------------------------------------------*/
/*------------------------- File PlanningBlock.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PlanningBlock class.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PlanningBlock.h"

#include "PlanningLandmarks.h"

#include "PlanningMutexes.h"

#include "LinearFunction.h"

#include "Solver.h"

#include "ColVariableSolution.h"

#include "RowConstraintSolution.h"

#include "ColRowSolution.h"

#include <algorithm>

#include <array>

#include <chrono>

#include <cmath>

#include <functional>

#include <iterator>

#include <map>

#include <numeric>

#include <queue>

#include <set>

#include <sstream>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register PlanningBlock in the Block factory

SMSpp_insert_in_factory_cpp_1( PlanningBlock );

// register PlanningBlockChange in the Change factory

SMSpp_insert_in_factory_cpp_1( PlanningBlockChange );

/*--------------------------------------------------------------------------*/
/*--------------------------- AUXILIARY FUNCTIONS --------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// reads the next line of \p input that is not empty, without the spaces
/// around it; false at the end of the input

bool next_line( std::istream & input , std::string & line )
{
 while( std::getline( input , line ) ) {
  const auto b = line.find_first_not_of( " \t\r" );
  if( b == std::string::npos )
   continue;
  const auto e = line.find_last_not_of( " \t\r" );
  line = line.substr( b , e - b + 1 );
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
/// the reader of output.sas, line by line, throwing with the prefix

class SASReader {
 public:
 SASReader( std::istream & in , const std::string & prfx )
  : f_in( in ) , f_prfx( prfx ) {}

 /// the next line, which has to be there
 std::string line( const char * what ) {
  std::string l;
  if( ! next_line( f_in , l ) )
   throw( std::invalid_argument( f_prfx + "end of input reading " + what ) );
  return( l );
  }

 /// the next line, which has to be the keyword kw
 void expect( const char * kw ) {
  if( line( kw ) != kw )
   throw( std::invalid_argument( f_prfx + "expected " + kw ) );
  }

 /// the integers in the next line, which has to have n of them
 std::vector< long > ints( Block::Index n , const char * what ) {
  std::istringstream is( line( what ) );
  std::vector< long > v( n );
  for( auto & x : v )
   if( ! ( is >> x ) )
    throw( std::invalid_argument( f_prfx + "error reading " + what ) );
  return( v );
  }

 /// the integer in the next line
 long one( const char * what ) { return( ints( 1 , what ).front() ); }

 private:
 std::istream & f_in;
 const std::string & f_prfx;
 };

/*--------------------------------------------------------------------------*/
/// whether some effect of some operator of \p ops has conditions

bool has_conditions( const std::vector< PlanningBlock::Operator > & ops )
{
 for( const auto & op : ops )
  for( const auto & e : op.f_effect )
   if( ! e.f_cond.empty() )
    return( true );
 return( false );
 }

/*--------------------------------------------------------------------------*/
/// the dimension of \p group of name \p name, 0 if it is not there

Block::Index dim_size( const netCDF::NcGroup & group ,
		       const std::string & name )
{
 auto d = group.getDim( name );
 return( d.isNull() ? 0 : Block::Index( d.getSize() ) );
 }

/*--------------------------------------------------------------------------*/
/// the variable of \p group of name \p name, of size n, as a vector

template< class T >
std::vector< T > get_vector( const netCDF::NcGroup & group ,
			     const std::string & name , Block::Index n ,
			     const std::string & prfx )
{
 std::vector< T > v( n );
 if( n ) {
  auto nv = group.getVar( name );
  if( nv.isNull() )
   throw( std::invalid_argument( prfx + name + " is missing" ) );
  nv.getVar( v.data() );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
/// adds to \p group the variable \p name over \p dim with the data of v

template< class T >
void put_vector( netCDF::NcGroup & group , const std::string & name ,
		 const netCDF::NcType & type , const netCDF::NcDim & dim ,
		 const std::vector< T > & v )
{
 if( v.empty() )
  return;
 auto nv = group.addVar( name , type , dim );
 nv.putVar( v.data() );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF PlanningBlock -------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::load( std::vector< Index > && Domain ,
			  std::vector< Index > && Init ,
			  std::vector< Prevail > && Goal ,
			  std::vector< Operator > && Ops ,
			  std::vector< int > && Layer ,
			  std::vector< Axiom > && Axioms )
{
 static const std::string _prfx = "PlanningBlock::load: ";

 if( Layer.empty() && ( ! Axioms.empty() ) )
  throw( std::invalid_argument( _prfx + "axioms with no derived "
				"variable" ) );
 if( ( ! Layer.empty() ) && ( Layer.size() != Domain.size() ) )
  throw( std::invalid_argument( _prfx + "the layers are not one per "
				"variable" ) );

 guts_of_destructor();  // discard the previous instance, if any

 v_Domain = std::move( Domain );
 v_Init = std::move( Init );
 v_Goal = std::move( Goal );
 v_Ops = std::move( Ops );
 v_Avail.assign( v_Ops.size() , true );
 f_condeff = has_conditions( v_Ops );
 set_axioms( std::move( Layer ) , std::move( Axioms ) );

 check_data( _prfx );

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 }  // end( PlanningBlock::load( memory ) )

/*--------------------------------------------------------------------------*/

void PlanningBlock::load( std::istream & input , char frmt )
{
 static const std::string _prfx = "PlanningBlock::load: ";

 SASReader in( input , _prfx );

 in.expect( "begin_version" );
 if( in.one( "the version" ) != 3 )
  throw( std::invalid_argument( _prfx + "only version 3 is supported" ) );
 in.expect( "end_version" );

 in.expect( "begin_metric" );
 const bool metric = in.one( "the metric" );
 in.expect( "end_metric" );

 const auto nv = in.one( "the number of variables" );
 if( nv < 0 )
  throw( std::invalid_argument( _prfx + "negative number of variables" ) );
 std::vector< Index > Domain( nv );
 std::vector< int > Layer( nv , -1 );
 for( Index k = 0 ; k < Index( nv ) ; ++k ) {
  auto & dv = Domain[ k ];
  in.expect( "begin_variable" );
  in.line( "the name of a variable" );
  const auto l = in.one( "the axiom layer" );
  if( l < -1 )
   throw( std::invalid_argument( _prfx + "wrong axiom layer" ) );
  Layer[ k ] = int( l );
  const auto d = in.one( "the size of a domain" );
  if( d <= 0 )
   throw( std::invalid_argument( _prfx + "empty domain" ) );
  dv = Index( d );
  for( long i = 0 ; i < d ; ++i )
   in.line( "the name of a value" );
  in.expect( "end_variable" );
  }

 // the mutex groups are only read over
 const auto nm = in.one( "the number of mutex groups" );
 for( long m = 0 ; m < nm ; ++m ) {
  in.expect( "begin_mutex_group" );
  const auto k = in.one( "the size of a mutex group" );
  for( long i = 0 ; i < k ; ++i )
   in.ints( 2 , "a fact of a mutex group" );
  in.expect( "end_mutex_group" );
  }

 in.expect( "begin_state" );
 std::vector< Index > Init( nv );
 for( auto & s : Init ) {
  const auto d = in.one( "the initial state" );
  if( d < 0 )
   throw( std::invalid_argument( _prfx + "negative initial value" ) );
  s = Index( d );
  }
 in.expect( "end_state" );

 in.expect( "begin_goal" );
 const auto ng = in.one( "the size of the goal" );
 std::vector< Prevail > Goal( ng );
 for( auto & g : Goal ) {
  const auto p = in.ints( 2 , "a fact of the goal" );
  if( ( p[ 0 ] < 0 ) || ( p[ 1 ] < 0 ) )
   throw( std::invalid_argument( _prfx + "negative fact in the goal" ) );
  g = { Index( p[ 0 ] ) , Index( p[ 1 ] ) };
  }
 in.expect( "end_goal" );

 const auto no = in.one( "the number of operators" );
 if( no < 0 )
  throw( std::invalid_argument( _prfx + "negative number of operators" ) );
 std::vector< Operator > Ops( no );
 for( auto & op : Ops ) {
  in.expect( "begin_operator" );
  op.f_name = in.line( "the name of an operator" );
  const auto np = in.one( "the number of prevail conditions" );
  op.f_prevail.resize( np );
  for( auto & p : op.f_prevail ) {
   const auto f = in.ints( 2 , "a prevail condition" );
   if( ( f[ 0 ] < 0 ) || ( f[ 1 ] < 0 ) )
    throw( std::invalid_argument( _prfx + "negative prevail condition" ) );
   p = { Index( f[ 0 ] ) , Index( f[ 1 ] ) };
   }
  const auto ne = in.one( "the number of effects" );
  op.f_effect.resize( ne );
  for( auto & e : op.f_effect ) {
   // the number of conditions, the conditions, the variable, the value
   // required and the new one
   std::istringstream is( in.line( "an effect" ) );
   long nc , v , pre , post;
   if( ! ( is >> nc ) || ( nc < 0 ) )
    throw( std::invalid_argument( _prfx + "error reading an effect" ) );
   std::vector< Prevail > cond( nc );
   for( auto & c : cond ) {
    long w , d;
    if( ! ( is >> w >> d ) )
     throw( std::invalid_argument( _prfx + "error reading an effect" ) );
    if( ( w < 0 ) || ( d < 0 ) )
     throw( std::invalid_argument( _prfx + "negative condition of an "
				   "effect" ) );
    c = { Index( w ) , Index( d ) };
    }
   if( ! ( is >> v >> pre >> post ) )
    throw( std::invalid_argument( _prfx + "error reading an effect" ) );
   if( ( v < 0 ) || ( pre < -1 ) || ( post < 0 ) )
    throw( std::invalid_argument( _prfx + "wrong effect" ) );
   e = { Index( v ) , int( pre ) , Index( post ) , std::move( cond ) };
   }
  const auto c = in.one( "the cost of an operator" );
  op.f_cost = metric ? double( c ) : 1;
  in.expect( "end_operator" );
  }

 // the rules: the body, then the head, the variable with its default
 // and the value it gives
 const auto na = in.one( "the number of axioms" );
 if( na < 0 )
  throw( std::invalid_argument( _prfx + "negative number of axioms" ) );
 std::vector< Axiom > Axioms( na );
 for( auto & ax : Axioms ) {
  in.expect( "begin_rule" );
  const auto nb = in.one( "the size of the body of a rule" );
  if( nb < 0 )
   throw( std::invalid_argument( _prfx + "negative size of a body" ) );
  ax.f_body.resize( nb );
  for( auto & b : ax.f_body ) {
   const auto f = in.ints( 2 , "a fact of the body of a rule" );
   if( ( f[ 0 ] < 0 ) || ( f[ 1 ] < 0 ) )
    throw( std::invalid_argument( _prfx + "negative fact in a body" ) );
   b = { Index( f[ 0 ] ) , Index( f[ 1 ] ) };
   }
  const auto h = in.ints( 3 , "the head of a rule" );
  if( ( h[ 0 ] < 0 ) || ( h[ 0 ] >= nv ) || ( h[ 1 ] < 0 ) || ( h[ 2 ] < 0 ) )
   throw( std::invalid_argument( _prfx + "wrong head of a rule" ) );
  if( Init[ h[ 0 ] ] != Index( h[ 1 ] ) )
   throw( std::invalid_argument( _prfx + "the default of a rule is not the "
				 "initial value of its variable" ) );
  ax.f_var = Index( h[ 0 ] );
  ax.f_value = Index( h[ 2 ] );
  in.expect( "end_rule" );
  }

 if( std::none_of( Layer.begin() , Layer.end() ,
		   []( int l ) { return( l >= 0 ); } ) )
  Layer.clear();
 load( std::move( Domain ) , std::move( Init ) , std::move( Goal ) ,
       std::move( Ops ) , std::move( Layer ) , std::move( Axioms ) );

 }  // end( PlanningBlock::load( istream ) )

/*--------------------------------------------------------------------------*/

void PlanningBlock::deserialize( const netCDF::NcGroup & group )
{
 static const std::string _prfx = "PlanningBlock::deserialize: ";

 const auto nv = dim_size( group , "NumVars" );
 const auto ng = dim_size( group , "NumGoals" );
 const auto no = dim_size( group , "NumOperators" );
 const auto np = dim_size( group , "NumPrevails" );
 const auto ne = dim_size( group , "NumEffects" );

 auto dom = get_vector< int >( group , "Domain" , nv , _prfx );
 auto init = get_vector< int >( group , "Init" , nv , _prfx );
 auto gvar = get_vector< int >( group , "GoalVar" , ng , _prfx );
 auto gval = get_vector< int >( group , "GoalVal" , ng , _prfx );
 auto cost = get_vector< double >( group , "Cost" , no , _prfx );
 auto avail = get_vector< int >( group , "Available" , no , _prfx );
 auto pst = get_vector< int >( group , "PrevailStart" , no , _prfx );
 auto est = get_vector< int >( group , "EffectStart" , no , _prfx );
 auto pvar = get_vector< int >( group , "PrevailVar" , np , _prfx );
 auto pval = get_vector< int >( group , "PrevailVal" , np , _prfx );
 auto evar = get_vector< int >( group , "EffectVar" , ne , _prfx );
 auto epre = get_vector< int >( group , "EffectPre" , ne , _prfx );
 auto epost = get_vector< int >( group , "EffectPost" , ne , _prfx );

 // the conditions of the effects, if any
 const auto nc = dim_size( group , "NumEffectConds" );
 auto cst = get_vector< int >( group , "EffectCondStart" , nc ? ne : 0 ,
			       _prfx );
 auto cvar = get_vector< int >( group , "EffectCondVar" , nc , _prfx );
 auto cval = get_vector< int >( group , "EffectCondVal" , nc , _prfx );
 if( ( ! cst.empty() ) && ( cst[ 0 ] != 0 ) )
  throw( std::invalid_argument( _prfx + "EffectCondStart does not start "
				"from 0" ) );

 // the layers and the axioms, if any
 std::vector< int > layer;
 if( ! group.getVar( "Layer" ).isNull() )
  layer = get_vector< int >( group , "Layer" , nv , _prfx );
 const auto na = dim_size( group , "NumAxioms" );
 const auto nac = dim_size( group , "NumAxiomConds" );
 auto avar = get_vector< int >( group , "AxiomVar" , na , _prfx );
 auto aval = get_vector< int >( group , "AxiomValue" , na , _prfx );
 auto ast = get_vector< int >( group , "AxiomCondStart" , nac ? na : 0 ,
			       _prfx );
 auto acvar = get_vector< int >( group , "AxiomCondVar" , nac , _prfx );
 auto acval = get_vector< int >( group , "AxiomCondVal" , nac , _prfx );
 if( ( ! ast.empty() ) && ( ast[ 0 ] != 0 ) )
  throw( std::invalid_argument( _prfx + "AxiomCondStart does not start "
				"from 0" ) );
 for( auto l : layer )
  if( l < -1 )
   throw( std::invalid_argument( _prfx + "wrong Layer" ) );

 const auto nonneg = [ & ]( const std::vector< int > & v ,
			    const char * what ) {
  for( auto x : v )
   if( x < 0 )
    throw( std::invalid_argument( _prfx + "negative " + what ) );
  };
 nonneg( dom , "Domain" );
 nonneg( init , "Init" );
 nonneg( gvar , "GoalVar" );
 nonneg( gval , "GoalVal" );
 nonneg( pvar , "PrevailVar" );
 nonneg( pval , "PrevailVal" );
 nonneg( evar , "EffectVar" );
 nonneg( epost , "EffectPost" );
 nonneg( cvar , "EffectCondVar" );
 nonneg( cval , "EffectCondVal" );
 nonneg( avar , "AxiomVar" );
 nonneg( aval , "AxiomValue" );
 nonneg( acvar , "AxiomCondVar" );
 nonneg( acval , "AxiomCondVal" );

 std::vector< Axiom > axioms( na );
 for( Index a = 0 ; a < na ; ++a ) {
  axioms[ a ].f_var = Index( avar[ a ] );
  axioms[ a ].f_value = Index( aval[ a ] );
  if( nac ) {
   const Index c0 = ast[ a ] , c1 = ( a + 1 < na ) ? ast[ a + 1 ] : nac;
   if( ( ast[ a ] < 0 ) || ( c0 > c1 ) || ( c1 > nac ) )
    throw( std::invalid_argument( _prfx + "wrong AxiomCondStart" ) );
   for( Index k = c0 ; k < c1 ; ++k )
    axioms[ a ].f_body.emplace_back( Index( acvar[ k ] ) ,
				     Index( acval[ k ] ) );
   }
  }
 if( std::none_of( layer.begin() , layer.end() ,
		   []( int l ) { return( l >= 0 ); } ) )
  layer.clear();
 if( layer.empty() && na )
  throw( std::invalid_argument( _prfx + "axioms with no derived "
				"variable" ) );

 guts_of_destructor();

 v_Domain.assign( dom.begin() , dom.end() );
 v_Init.assign( init.begin() , init.end() );
 v_Goal.resize( ng );
 for( Index i = 0 ; i < ng ; ++i )
  v_Goal[ i ] = { Index( gvar[ i ] ) , Index( gval[ i ] ) };

 v_Ops.resize( no );
 v_Avail.assign( no , true );
 for( Index o = 0 ; o < no ; ++o ) {
  const Index p0 = pst[ o ] , p1 = ( o + 1 < no ) ? pst[ o + 1 ] : np;
  const Index e0 = est[ o ] , e1 = ( o + 1 < no ) ? est[ o + 1 ] : ne;
  if( ( p0 > p1 ) || ( p1 > np ) || ( e0 > e1 ) || ( e1 > ne ) )
   throw( std::invalid_argument( _prfx + "wrong PrevailStart or "
				 "EffectStart" ) );
  auto & op = v_Ops[ o ];
  op.f_name = "op" + std::to_string( o );
  op.f_cost = cost[ o ];
  for( Index i = p0 ; i < p1 ; ++i )
   op.f_prevail.emplace_back( Index( pvar[ i ] ) , Index( pval[ i ] ) );
  for( Index i = e0 ; i < e1 ; ++i ) {
   std::vector< Prevail > cond;
   if( nc ) {
    const Index c0 = cst[ i ] , c1 = ( i + 1 < ne ) ? cst[ i + 1 ] : nc;
    if( ( cst[ i ] < 0 ) || ( c0 > c1 ) || ( c1 > nc ) )
     throw( std::invalid_argument( _prfx + "wrong EffectCondStart" ) );
    for( Index k = c0 ; k < c1 ; ++k )
     cond.emplace_back( Index( cvar[ k ] ) , Index( cval[ k ] ) );
    }
   op.f_effect.push_back( { Index( evar[ i ] ) , epre[ i ] ,
			    Index( epost[ i ] ) , std::move( cond ) } );
   }
  v_Avail[ o ] = avail[ o ];
  }
 f_condeff = has_conditions( v_Ops );
 set_axioms( std::move( layer ) , std::move( axioms ) );

 check_data( _prfx );

 // the design costs, if they are there
 if( ! group.getVar( "DesignCost" ).isNull() ) {
  auto dc = get_vector< double >( group , "DesignCost" , no , _prfx );
  set_design_costs( std::move( dc ) );
  }

 // the budgets, if they are there
 if( ! group.getVar( "Budget" ).isNull() ) {
  auto bd = get_vector< double >( group , "Budget" , no , _prfx );
  set_operator_budgets( std::move( bd ) );
  }

 // the groups of kGroups and the center of kStar, if they are there
 const auto ngr = dim_size( group , "NumGroups" );
 if( ngr ) {
  const auto ngv = dim_size( group , "NumGroupVars" );
  auto gst = get_vector< int >( group , "GroupStart" , ngr , _prfx );
  auto gvr = get_vector< int >( group , "GroupVar" , ngv , _prfx );
  std::vector< std::vector< Index > > groups( ngr );
  for( Index i = 0 ; i < ngr ; ++i ) {
   const Index e = ( i + 1 < ngr ) ? gst[ i + 1 ] : ngv;
   if( ( gst[ i ] < 0 ) || ( Index( gst[ i ] ) > e ) || ( e > ngv ) )
    throw( std::invalid_argument( _prfx + "wrong GroupStart" ) );
   for( Index k = gst[ i ] ; k < e ; ++k ) {
    if( gvr[ k ] < 0 )
     throw( std::invalid_argument( _prfx + "negative GroupVar" ) );
    groups[ i ].push_back( Index( gvr[ k ] ) );
    }
   }
  set_variable_groups( std::move( groups ) );
  }
 const auto nce = dim_size( group , "NumCenter" );
 if( nce ) {
  auto cen = get_vector< int >( group , "Center" , nce , _prfx );
  nonneg( cen , "Center" );
  set_star_center( std::vector< Index >( cen.begin() , cen.end() ) );
  }

 // the future cost, if asked for
 if( auto af = group.getAtt( "FutureCost" ) ; ! af.isNull() ) {
  int fc = 0;
  af.getValues( & fc );
  f_future = ( fc != 0 );
  }
 if( auto ac = group.getAtt( "StateCopy" ) ; ! ac.isNull() ) {
  int sc = 0;
  ac.getValues( & sc );
  f_scopy = ( sc != 0 );
  }
 if( auto ag = group.getAtt( "GoalPenalty" ) ; ! ag.isNull() )
  ag.getValues( & f_gpen );
 if( auto as = group.getAtt( "SystematicGroups" ) ; ! as.isNull() ) {
  int k = 0;
  as.getValues( & k );
  f_sys = Index( std::max( k , 0 ) );
  }
 if( auto al = group.getAtt( "LabelCombination" ) ; ! al.isNull() ) {
  int lc = 0;
  al.getValues( & lc );
  f_lcomb = ( lc != 0 );
  }

 // the structure, if the PlanningBlock that was saved had one
 if( auto as = group.getAtt( "Structure" ) ; ! as.isNull() ) {
  int st = kNoStructure;
  as.getValues( & st );
  double val = 0;
  if( auto av = group.getAtt( "StructureValue" ) ; ! av.isNull() )
   av.getValues( & val );
  SimpleConfiguration< std::pair< int , double > > sc( { st , val } );
  set_structure( & sc );
  }

 Block::deserialize( group );  // this issues the NBModification

 }  // end( PlanningBlock::deserialize )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_structure( Configuration * strc )
{
 static const std::string _prfx = "PlanningBlock::set_structure: ";

 if( ( ! strc ) && f_BlockConfig )
  strc = f_BlockConfig->f_structure_Configuration;

 if( ! strc )  // no choice is being made
  return;

 int st;
 double val = 0;
 if( auto c = dynamic_cast< SimpleConfiguration< int > * >( strc ) )
  st = c->value();
 else
  if( auto cp = dynamic_cast< SimpleConfiguration<
	                  std::pair< int , double > > * >( strc ) ) {
   st = cp->value().first;
   val = cp->value().second;
   }
  else
   throw( std::invalid_argument( _prfx + "the structure is a "
				 "SimpleConfiguration< int > or < std::pair<"
				 " int , double > >" ) );

 if( ( st != kNoStructure ) && ( st != kStatic ) && ( st != kTimeExpanded ) &&
     ( st != kGroups ) && ( st != kChoose ) && ( st != kStar ) )
  throw( std::invalid_argument( _prfx + "unknown structure " +
				std::to_string( st ) ) );

 const bool timed = ( st == kTimeExpanded ) || ( st == kStar );
 Index T = 0;
 if( timed ) {
  if( val < 1 )
   throw( std::invalid_argument( _prfx + "a structure over a horizon needs "
				 "a positive horizon" ) );
  T = Index( val );
  }
 const double bound = ( ! timed ) && ( val > 0 ) ? val : 0;

 // the options in the extra Configuration of the BlockConfig, if any:
 // the k of set_systematic_groups(), set_label_combination(), the landmark
 // rows, the pruning by h^2 and the rule of kChoose, the disambiguation,
 // the shrinking, the pair rows, the visit rows and the cover
 Index sys = f_sys;
 bool lcomb = f_lcomb;
 const bool lmrows = f_lmrows;
 const std::array< bool , 5 > dbp = { f_h2dis , f_bisim , f_pairs ,
				      f_visits , f_cover };
 BlockSolverConfig * bsc = nullptr;
 read_options( sys , lcomb , & bsc );
 const bool new_lm = ( lmrows != f_lmrows );
 f_lmrows = lmrows;  // the new one with the structure built anew, below
 const std::array< bool , 5 > new_dbp = { f_h2dis , f_bisim , f_pairs ,
					  f_visits , f_cover };

 // the pruning comes before the structure, which is built on the task;
 // the disambiguation needs its mutexes
 if( ( ( f_h2 && ( ! f_pruned ) ) || ( f_h2dis && ( ! f_h2mx ) ) ) &&
     ! ( AR & HasVar ) )
  prune_task( f_h2time , f_h2mem );

 // the choice of kChoose, made once: after the abstract representation the
 // structure is the one chosen then
 if( st == kChoose )
  st = ( AR & HasVar ) ? f_structure
                       : choose_structure( sys , lcomb , bound , bsc );

 // the disambiguation, the shrinking, the pair and visit rows and the
 // cover as the landmark rows: the new ones with the structure built anew,
 // below
 f_h2dis = dbp[ 0 ];
 f_bisim = dbp[ 1 ];
 f_pairs = dbp[ 2 ];
 f_visits = dbp[ 3 ];
 f_cover = dbp[ 4 ];

 const bool same_opts = ( sys == f_sys ) && ( lcomb == f_lcomb ) &&
                        ( ! new_lm ) && ( new_dbp == dbp );

 if( ( st == f_structure ) && ( T == f_horizon ) && ( bound == f_bound ) &&
     same_opts && ( ( st == kNoStructure ) || is_built() ) )
  return;  // the structure is the one asked for

 if( AR & HasVar )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );

 clear_structure();
 f_structure = st;
 f_horizon = T;
 f_bound = bound;
 f_sys = sys;
 f_lcomb = lcomb;
 if( new_lm )
  f_lmrows = ! f_lmrows;
 f_h2dis = new_dbp[ 0 ];
 f_bisim = new_dbp[ 1 ];
 f_pairs = new_dbp[ 2 ];
 f_visits = new_dbp[ 3 ];
 f_cover = new_dbp[ 4 ];
 if( f_structure != kNoStructure )
  build_structure();

 }  // end( PlanningBlock::set_structure )

/*--------------------------------------------------------------------------*/

void PlanningBlock::read_options( Index & sys , bool & lcomb ,
				  BlockSolverConfig ** bsc )
{
 static const std::string _prfx = "PlanningBlock::set_structure: ";

 if( ! f_BlockConfig )
  return;
 auto extra = f_BlockConfig->f_extra_Configuration;

 const auto groups = [ & ]( Configuration * c ) {
  auto e = dynamic_cast< SimpleConfiguration< std::pair< int , int > > * >(
									  c );
  if( ! e )
   throw( std::invalid_argument( _prfx + "the groups are a "
				 "SimpleConfiguration< std::pair< int , int"
				 " > >" ) );
  sys = Index( std::max( e->value().first , 0 ) );
  lcomb = ( e->value().second != 0 );
  };

 if( dynamic_cast< SimpleConfiguration< std::pair< int , int > > * >(
								 extra ) ) {
  groups( extra );
  return;
  }

 auto opts = dynamic_cast< SimpleConfiguration<
	      std::map< std::string , Configuration * > > * >( extra );
 if( ! opts )
  return;

 const auto integer = [ & ]( const std::string & key , Configuration * c ) {
  auto e = dynamic_cast< SimpleConfiguration< int > * >( c );
  if( ! e )
   throw( std::invalid_argument( _prfx + key + " is a "
				 "SimpleConfiguration< int >" ) );
  return( e->value() );
  };
 const auto real = [ & ]( const std::string & key , Configuration * c ) {
  if( auto e = dynamic_cast< SimpleConfiguration< double > * >( c ) )
   return( e->value() );
  if( auto e = dynamic_cast< SimpleConfiguration< int > * >( c ) )
   return( double( e->value() ) );
  throw( std::invalid_argument( _prfx + key + " is a "
				"SimpleConfiguration< double >" ) );
  };

 for( const auto & [ key , c ] : opts->value() ) {
  if( ! c )
   continue;
  if( key == "groups" )
   groups( c );
  else if( key == "landmarks" )
   f_lmrows = ( integer( key , c ) != 0 );
  else if( key == "visits" )
   f_visits = ( integer( key , c ) != 0 );
  else if( key == "cover" )
   f_cover = ( integer( key , c ) != 0 );
  else if( key == "h2" )
   f_h2 = ( integer( key , c ) != 0 );
  else if( key == "h2_time" )
   f_h2time = real( key , c );
  else if( key == "h2_memory" )
   f_h2mem = real( key , c );
  else if( key == "h2_disambiguation" )
   f_h2dis = ( integer( key , c ) != 0 );
  else if( key == "bisimulation" )
   f_bisim = ( integer( key , c ) != 0 );
  else if( key == "pairs" )
   f_pairs = ( integer( key , c ) != 0 );
  else if( key == "pairs_eps" )
   f_peps = real( key , c );
  else if( key == "choice_ratio" )
   f_cratio = real( key , c );
  else if( key == "choice_arcs" )
   f_carcs = real( key , c );
  else if( key == "choice_time" )
   f_ctime = real( key , c );
  else if( key == "choice_solver" ) {
   *bsc = dynamic_cast< BlockSolverConfig * >( c );
   if( ! *bsc )
    throw( std::invalid_argument( _prfx + "choice_solver is a "
				  "BlockSolverConfig" ) );
   }
  else
   throw( std::invalid_argument( _prfx + "unknown option " + key ) );
  }
 }  // end( PlanningBlock::read_options )

/*--------------------------------------------------------------------------*/

double PlanningBlock::group_arcs(
		 const std::vector< std::vector< Index > > & groups ) const
{
 // for each group and each operator that changes one of its variables,
 // the assignments to the group that agree with the conditions of the
 // operator on it, times the values that its effects may give to each
 // variable there (at most one more than its conditional effects on it),
 // and the arcs into the sink
 double arcs = 0;
 std::vector< int > cond( get_NVars() , -1 );
 std::vector< bool > chg( get_NVars() , false );
 std::vector< Index > nce( get_NVars() , 0 );
 for( const auto & op : v_Ops ) {
  for( const auto & [ w , d ] : op.f_prevail )
   cond[ w ] = int( d );
  for( const auto & e : op.f_effect ) {
   if( e.f_pre >= 0 )
    cond[ e.f_var ] = e.f_pre;
   if( e.f_pre != int( e.f_post ) )
    chg[ e.f_var ] = true;
   if( ! e.f_cond.empty() )
    ++nce[ e.f_var ];
   }
  for( const auto & g : groups ) {
   bool touched = false;
   double n = 1;
   for( auto v : g ) {
    touched = touched || chg[ v ];
    if( cond[ v ] < 0 )
     n *= v_Domain[ v ];
    if( nce[ v ] > 0 )
     n *= std::min( v_Domain[ v ] , nce[ v ] + 1 );
    }
   if( touched )
    arcs += n;
   }
  for( const auto & [ w , d ] : op.f_prevail )
   cond[ w ] = -1;
  for( const auto & e : op.f_effect ) {
   cond[ e.f_var ] = -1;
   chg[ e.f_var ] = false;
   nce[ e.f_var ] = 0;
   }
  }
 for( const auto & g : groups ) {
  double n = 1;
  for( auto v : g )
   n *= v_Domain[ v ];
  arcs += n;
  }
 return( arcs );

 }  // end( PlanningBlock::group_arcs )

/*--------------------------------------------------------------------------*/

double PlanningBlock::relaxation_bound( int st , Index sys , bool lcomb ,
					double bound , BlockSolverConfig * bsc ,
					double & secs ) const
{
 static const std::string _prfx = "PlanningBlock::set_structure: ";

 // a copy of the task with the structure st, no landmark row and the
 // Variable of the BlockConfig, solved by the Solver of bsc, which a
 // cleared BlockSolverConfig removes before the copy goes
 auto pb = new PlanningBlock();
 BlockSolverConfig * cbsc = nullptr;
 const auto cleanup = [ & ]() {
  if( cbsc ) {
   cbsc->clear();
   cbsc->apply( pb );
   delete cbsc;
   }
  delete pb;
  };

 double value = 0;
 try {
  auto ops = v_Ops;
  pb->load( std::vector< Index >( v_Domain ) ,
	    std::vector< Index >( v_Init ) ,
	    std::vector< Prevail >( v_Goal ) , std::move( ops ) ,
	    std::vector< int >( v_Layer ) , std::vector< Axiom >( v_Axioms ) );
  pb->v_Avail = v_Avail;
  pb->v_Budget = v_Budget;
  pb->f_gpen = f_gpen;
  pb->f_sys = sys;
  pb->f_cover = f_cover;
  pb->f_visits = f_visits;
  pb->f_lcomb = lcomb;
  pb->v_groups_set = v_groups_set;
  pb->f_h2dis = f_h2dis;
  pb->f_bisim = f_bisim;
  pb->f_h2mx = f_h2mx;
  pb->f_structure = st;
  pb->f_bound = bound;
  pb->build_structure();
  pb->generate_abstract_variables(
			  f_BlockConfig->f_static_variables_Configuration );

  cbsc = bsc->clone();
  cbsc->apply( pb );
  if( pb->get_registered_solvers().empty() )
   throw( std::logic_error( _prfx + "choice_solver registers no Solver" ) );
  auto solver = pb->get_registered_solvers().front();
  const auto start = std::chrono::steady_clock::now();
  solver->compute();
  secs = std::chrono::duration< double >( std::chrono::steady_clock::now()
					  - start ).count();
  value = solver->get_lb();
  }
 catch( ... ) {
  cleanup();
  throw;
  }

 cleanup();
 return( value );

 }  // end( PlanningBlock::relaxation_bound )

/*--------------------------------------------------------------------------*/

int PlanningBlock::choose_structure( Index sys , bool lcomb , double bound ,
				     BlockSolverConfig * bsc )
{
 // (i) the size of the graphs of the groups
 const auto saved = f_sys;
 f_sys = sys;
 const auto groups = primary_groups( v_groups_set.empty() ? default_groups()
			                                : v_groups_set );
 f_sys = saved;
 if( group_arcs( groups ) > f_carcs )
  return( kStatic );
 if( ( ! bsc ) || bsc->get_SolverNames().empty() )
  return( kGroups );

 // (ii) and (iii) the two relaxations at the initial state
 double ts , tg;
 const double hs = relaxation_bound( kStatic , sys , lcomb , bound , bsc ,
				     ts );
 const double hg = relaxation_bound( kGroups , sys , lcomb , bound , bsc ,
				     tg );
 if( ( hg > hs ) && ( hg >= f_cratio * hs ) &&
     ( ( f_ctime <= 0 ) || ( tg <= f_ctime ) ) )
  return( kGroups );
 return( kStatic );

 }  // end( PlanningBlock::choose_structure )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_variable_groups(
			     std::vector< std::vector< Index > > && groups )
{
 static const std::string _prfx = "PlanningBlock::set_variable_groups: ";

 for( const auto & g : groups ) {
  if( g.empty() )
   throw( std::invalid_argument( _prfx + "empty group" ) );
  std::vector< bool > in( get_NVars() , false );
  for( auto v : g ) {
   if( ( v >= get_NVars() ) || in[ v ] )
    throw( std::invalid_argument( _prfx + "wrong or repeated variable " +
				  std::to_string( v ) ) );
   in[ v ] = true;
   }
  }

 rebuild_if( kGroups , _prfx );
 v_groups_set = std::move( groups );
 if( ( f_structure == kGroups ) && ! is_built() )
  build_structure();

 }  // end( PlanningBlock::set_variable_groups )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_systematic_groups( Index k )
{
 static const std::string _prfx = "PlanningBlock::set_systematic_groups: ";

 if( k == f_sys )
  return;
 rebuild_if( kGroups , _prfx );
 f_sys = k;
 if( ( f_structure == kGroups ) && ! is_built() )
  build_structure();

 }  // end( PlanningBlock::set_systematic_groups )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_label_combination( bool lc )
{
 static const std::string _prfx = "PlanningBlock::set_label_combination: ";

 if( lc == f_lcomb )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_lcomb = lc;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_label_combination )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_landmark_rows( bool lm )
{
 static const std::string _prfx = "PlanningBlock::set_landmark_rows: ";

 if( lm == f_lmrows )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_lmrows = lm;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_landmark_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_visit_rows( bool vr )
{
 static const std::string _prfx = "PlanningBlock::set_visit_rows: ";

 if( vr == f_visits )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_visits = vr;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_visit_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_group_cover( bool gc )
{
 static const std::string _prfx = "PlanningBlock::set_group_cover: ";

 if( gc == f_cover )
  return;
 rebuild_if( kGroups , _prfx );
 f_cover = gc;
 if( ( f_structure == kGroups ) && ! is_built() )
  build_structure();

 }  // end( PlanningBlock::set_group_cover )

/*--------------------------------------------------------------------------*/

PlanningLMCut & PlanningBlock::get_lmcut( void )
{
 if( ! f_lmcut )
  f_lmcut = new PlanningLMCut( *this );
 return( *f_lmcut );
 }

/*--------------------------------------------------------------------------*/

int PlanningBlock::prune_task( double max_time , double max_mbytes )
{
 static const std::string _prfx = "PlanningBlock::prune_task: ";

 if( AR & HasVar )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the task can no longer "
			   "be changed" ) );

 // the mutexes are kept for the disambiguation, if it is asked for: they
 // are of facts, which the removal of operators leaves as they are
 auto h2p = std::make_shared< PlanningH2 >( *this );
 const auto & h2 = *h2p;
 const int status = h2p->compute( max_time , max_mbytes );
 if( f_h2dis )
  f_h2mx = h2p;
 else
  f_h2mx.reset();
 f_pruned = true;
 f_h2mutex = h2.get_NMutexes();
 f_h2unr = h2.get_unreachable_facts();
 const auto & dead = h2.get_dead_ops();
 if( dead.empty() )
  return( status );

 // the operators that stay, in their order, with their original index
 std::vector< bool > out( get_NOps() , false );
 for( auto o : dead )
  out[ o ] = true;
 std::vector< Operator > ops;
 std::vector< bool > avail;
 std::vector< double > dcost , budget;
 std::vector< Index > orig;
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  if( out[ o ] ) {
   v_pruned.push_back( get_original_op( o ) );
   continue;
   }
  ops.push_back( std::move( v_Ops[ o ] ) );
  avail.push_back( v_Avail[ o ] );
  if( ! v_DCost.empty() )
   dcost.push_back( v_DCost[ o ] );
  if( ! v_Budget.empty() )
   budget.push_back( v_Budget[ o ] );
  orig.push_back( get_original_op( o ) );
  }
 std::sort( v_pruned.begin() , v_pruned.end() );

 const bool built = is_built();
 if( built )
  clear_structure();
 v_Ops = std::move( ops );
 v_Avail = std::move( avail );
 v_DCost = std::move( dcost );
 v_Budget = std::move( budget );
 v_orig = std::move( orig );
 delete f_lmcut;
 f_lmcut = nullptr;
 f_tpair = false;
 v_tpair.clear();
 m_tpair.clear();
 v_veff.clear();
 if( built )
  build_structure();

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 return( status );

 }  // end( PlanningBlock::prune_task )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< Block::Index > >
PlanningBlock::systematic_groups( Index k ) const
{
 const Index nv = get_NVars();
 using Pattern = std::vector< Index >;
 std::vector< Pattern > out;
 if( k == 0 )
  return( out );

 // the causal graph: pre_to_eff successors, eff_to_eff neighbours, and
 // the eff_pre neighbours (predecessors along pre_to_eff)
 std::vector< std::set< Index > > succ( nv ) , effpre( nv );
 for( const auto & op : v_Ops ) {
  std::vector< Index > pre , eff;
  for( const auto & [ w , d ] : op.f_prevail )
   if( ! is_derived( w ) )
    pre.push_back( w );
  for( const auto & e : op.f_effect ) {
   eff.push_back( e.f_var );
   if( e.f_pre >= 0 )
    pre.push_back( e.f_var );
   }
  for( auto u : pre )
   for( auto v : eff )
    if( u != v ) {
     succ[ u ].insert( v );
     effpre[ v ].insert( u );
     }
  // the conditions of an effect are preconditions of its variable
  for( const auto & e : op.f_effect )
   for( const auto & [ u , d ] : e.f_cond )
    if( ( u != e.f_var ) && ( ! is_derived( u ) ) ) {
     succ[ u ].insert( e.f_var );
     effpre[ e.f_var ].insert( u );
     }
  for( auto v1 : eff )
   for( auto v2 : eff )
    if( v1 != v2 )
     succ[ v1 ].insert( v2 );
  }

 std::set< Pattern > seen;
 const auto enqueue = [ & ]( std::vector< Pattern > & q , Pattern && p ) {
  if( seen.insert( p ).second )
   q.push_back( std::move( p ) );
  };
 const auto eff_pre_neighbours = [ & ]( const Pattern & p ) {
  std::set< Index > n;
  for( auto v : p )
   n.insert( effpre[ v ].begin() , effpre[ v ].end() );
  for( auto v : p )
   n.erase( v );
  return( n );
  };

 // the SGA patterns, grown from the goal variables, by size
 std::vector< Pattern > sga;
 for( const auto & g : v_Goal )
  if( ! is_derived( g.first ) )
   enqueue( sga , { g.first } );
 for( Index i = 0 ; i < sga.size() ; ++i ) {
  if( sga[ i ].size() >= k )
   continue;
  for( auto u : eff_pre_neighbours( sga[ i ] ) ) {
   Pattern p = sga[ i ];
   p.push_back( u );
   std::sort( p.begin() , p.end() );
   enqueue( sga , std::move( p ) );
   }
  }

 // the SGA patterns that contain each variable, by size
 std::vector< std::vector< Index > > with( nv );
 for( Index i = 0 ; i < sga.size() ; ++i )
  for( auto v : sga[ i ] )
   with[ v ].push_back( i );

 // the interesting patterns: the SGA ones, and the unions of two disjoint
 // ones through a connection point
 seen.clear();
 for( const auto & p : sga ) {
  Pattern q = p;
  enqueue( out , std::move( q ) );
  }
 for( Index i = 0 ; i < out.size() ; ++i ) {
  const Pattern p = out[ i ];
  std::set< Index > cp;
  for( auto v : p )
   cp.insert( succ[ v ].begin() , succ[ v ].end() );
  for( auto v : p )
   cp.erase( v );
  for( auto u : eff_pre_neighbours( p ) )
   cp.erase( u );
  for( auto c : cp )
   for( auto j : with[ c ] ) {
    const auto & s2 = sga[ j ];
    if( p.size() + s2.size() > k )
     break;
    if( std::any_of( s2.begin() , s2.end() , [ & ]( Index v ) {
	  return( std::binary_search( p.begin() , p.end() , v ) ); } ) )
     continue;
    Pattern u = p;
    u.insert( u.end() , s2.begin() , s2.end() );
    std::sort( u.begin() , u.end() );
    enqueue( out , std::move( u ) );
    }
  }
 return( out );

 }  // end( PlanningBlock::systematic_groups )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_design_costs( std::vector< double > && costs )
{
 static const std::string _prfx = "PlanningBlock::set_design_costs: ";

 if( ( ! costs.empty() ) && ( costs.size() != get_NOps() ) )
  throw( std::invalid_argument( _prfx + "one design cost per operator" ) );
 for( auto c : costs )
  if( ( ! ( c >= 0 ) ) || ( c == Inf< double >() ) )
   throw( std::invalid_argument( _prfx + "wrong design cost" ) );

 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 v_DCost = std::move( costs );
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_design_costs )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_operator_budgets( std::vector< double > && budgets )
{
 static const std::string _prfx = "PlanningBlock::set_operator_budgets: ";

 if( ( ! budgets.empty() ) && ( budgets.size() != get_NOps() ) )
  throw( std::invalid_argument( _prfx + "one budget per operator" ) );
 for( auto b : budgets )
  if( ( ! ( b >= 0 ) ) ||
      ( ( b < Inf< double >() ) && ( b != std::floor( b ) ) ) )
   throw( std::invalid_argument( _prfx + "wrong budget" ) );
 const auto finite = []( double b ) { return( b < Inf< double >() ); };
 if( is_timed() && std::any_of( budgets.begin() , budgets.end() , finite ) )
  throw( std::invalid_argument( _prfx + "a structure over a horizon has no "
				"budgets" ) );

 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 v_Budget = std::move( budgets );
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_operator_budgets )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_future_cost( bool fc )
{
 static const std::string _prfx = "PlanningBlock::set_future_cost: ";

 if( fc == f_future )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_future = fc;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_future_cost )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_state_copy( bool sc )
{
 static const std::string _prfx = "PlanningBlock::set_state_copy: ";

 if( sc == f_scopy )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_scopy = sc;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_state_copy )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_goal_penalty( double p )
{
 static const std::string _prfx = "PlanningBlock::set_goal_penalty: ";

 if( ! ( p >= 0 ) || ( p == Inf< double >() ) )
  throw( std::invalid_argument( _prfx + "the penalty is finite and >= 0" ) );
 if( p == f_gpen )
  return;
 if( ( f_structure != kNoStructure ) && ( AR & HasVar ) )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 const bool built = is_built();
 if( built )
  clear_structure();
 f_gpen = p;
 if( built )
  build_structure();

 }  // end( PlanningBlock::set_goal_penalty )

/*--------------------------------------------------------------------------*/

double PlanningBlock::goal_cost( Index i , Index n ) const
{
 if( agrees_with_goal( i , n ) )
  return( 0 );
 return( f_gpen > 0 ? f_gpen : Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

FRowConstraint * PlanningBlock::get_state_row( Index v , Index d ) const
{
 if( ! v_scrow )
  return( get_flow( v )->i2p_e( d ) );
 if( d + 1 >= v_Domain.at( v ) )  // the last value: implied
  return( nullptr );
 Index k = d;
 for( Index w = 0 ; w < v ; ++w )
  k += v_Domain[ w ] - 1;
 return( & v_scrow->at( k ) );
 }

/*--------------------------------------------------------------------------*/

Block::Index PlanningBlock::get_state_size( void ) const
{
 Index n = 0;
 for( auto d : v_Domain )
  n += d;
 return( n );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_dual_distances( Index i , std::vector< double > & d )
 const
{
 static const std::string _prfx = "PlanningBlock::get_dual_distances: ";

 // the copy of the state is only over a horizon [see build_structure()]
 if( ( f_structure != kStatic ) && ( f_structure != kGroups ) )
  throw( std::logic_error( _prfx + "only kStatic and kGroups" ) );
 if( ! ( AR & HasCns ) )
  throw( std::logic_error( _prfx + "the abstract constraints are not "
			   "there" ) );

 const MCFBlock * mcf = get_flow( i );
 const Index na = mcf->get_NArcs();
 const Index nn = mcf->get_NNodes();
 const Index tau = factor_size( i );

 // the dual of the linking row of each arc, 0 for those into the sink; the
 // rows are in the order of generate_abstract_constraints()
 std::vector< double > kappa( na , 0 );
 Index k = 0;
 for( Index o = 0 ; o < get_NOps() ; ++o )
  for( Index e = 0 ; e < v_arcs[ o ].size() ; ++e ) {
   const auto & [ f , arcs ] = v_arcs[ o ][ e ];
   if( v_lab[ f ][ v_labof[ o ][ e ] ].front() != o )
    continue;
   if( k >= v_link.size() )
    throw( std::logic_error( _prfx + "the linking rows do not match" ) );
   if( f == i ) {
    const double y = v_link[ k ].get_dual();
    for( auto a : arcs )
     kappa[ a ] = y;
    }
   ++k;
   }

 // the lengths max( d_a , 0 ) of the open arcs of positive capacity, < 0
 // for the others
 std::vector< double > pi( nn );
 for( Index n = 0 ; n < nn ; ++n )
  pi[ n ] = mcf->get_pi( n );
 std::vector< double > len( na , -1 );
 for( Index a = 0 ; a < na ; ++a ) {
  if( mcf->is_deleted( a ) || mcf->is_closed( a ) )
   continue;
  const double C = mcf->get_C().empty() ? 0 : mcf->get_C( a );
  const double U = mcf->get_U( a );
  if( ( ! ( U > 0 ) ) || ( ! ( C < Inf< double >() ) ) )
   continue;
  const Index p = mcf->get_SN( a ) - 1;
  const Index q = mcf->get_EN( a ) - 1;
  const double da = C + pi[ p ] - pi[ q ] + kappa[ a ];
  if( ( U == Inf< double >() ) && ( da < 0 ) ) {
   const double tol = 1e-6 * std::max( 1.0 , std::abs( C ) +
					std::abs( pi[ p ] ) +
					std::abs( pi[ q ] ) +
					std::abs( kappa[ a ] ) );
   if( da < - tol )
    throw( NegativeReducedCost( _prfx + "arc " + std::to_string( a ) +
				" of factor " + std::to_string( i ) +
				" has a negative reduced cost" ) );
   }
  len[ a ] = std::max( da , 0.0 );
  }

 // Dijkstra from the sink on the reversed graph, the arcs by end node
 std::vector< Index > start( nn + 1 , 0 );
 for( Index a = 0 ; a < na ; ++a )
  if( len[ a ] >= 0 )
   ++start[ mcf->get_EN( a ) ];
 for( Index n = 0 ; n < nn ; ++n )
  start[ n + 1 ] += start[ n ];
 std::vector< Index > in( start[ nn ] );
 {
  std::vector< Index > pos( start.begin() , std::prev( start.end() ) );
  for( Index a = 0 ; a < na ; ++a )
   if( len[ a ] >= 0 )
    in[ pos[ mcf->get_EN( a ) - 1 ]++ ] = a;
  }
 std::vector< double > dist( nn , Inf< double >() );
 using QE = std::pair< double , Index >;
 std::priority_queue< QE , std::vector< QE > , std::greater< QE > > heap;
 dist[ tau ] = 0;
 heap.push( { 0.0 , tau } );
 while( ! heap.empty() ) {
  const auto [ du , u ] = heap.top();
  heap.pop();
  if( du > dist[ u ] )
   continue;
  for( Index j = start[ u ] ; j < start[ u + 1 ] ; ++j ) {
   const Index a = in[ j ];
   const Index p = mcf->get_SN( a ) - 1;
   if( const double dp = du + len[ a ] ; dp < dist[ p ] ) {
    dist[ p ] = dp;
    heap.push( { dp , p } );
    }
   }
  }

 d.assign( dist.begin() , std::next( dist.begin() , tau ) );

 }  // end( PlanningBlock::get_dual_distances )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_star_center( std::vector< Index > && center )
{
 static const std::string _prfx = "PlanningBlock::set_star_center: ";

 std::vector< bool > in( get_NVars() , false );
 for( auto v : center ) {
  if( ( v >= get_NVars() ) || in[ v ] )
   throw( std::invalid_argument( _prfx + "wrong or repeated variable " +
				 std::to_string( v ) ) );
  in[ v ] = true;
  }

 rebuild_if( kStar , _prfx );
 v_center_set = std::move( center );
 if( ( f_structure == kStar ) && ! is_built() )
  build_structure();

 }  // end( PlanningBlock::set_star_center )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_abstract_variables( Configuration * stvv )
{
 if( AR & HasVar )  // the Variable are there already
  return;           // nothing to do

 if( ( f_structure != kNoStructure ) && ! is_built() )
  build_structure();

 // the continuous relaxation, if the Configuration asks for it
 auto c = dynamic_cast< SimpleConfiguration< int > * >( stvv );
 if( ( ! c ) && f_BlockConfig )
  c = dynamic_cast< SimpleConfiguration< int > * >(
                        f_BlockConfig->f_static_variables_Configuration );
 if( c && ( ( c->value() == 1 ) || ( c->value() == 2 ) ) )
  for( auto x : v_x )
   x->set_type( ColVariable::kNonNegative , eNoMod );
 if( c && ( c->value() == 1 ) && v_Z )
  for( auto & z : *v_Z )
   z.set_type( ColVariable::kPosUnitary , eNoMod );
 if( c && ( c->value() == 1 ) && v_yvis )
  for( auto & y : *v_yvis )
   y.set_type( ColVariable::kPosUnitary , eNoMod );

 Block::generate_abstract_variables();  // these of the sub-Block

 // in a stage of SDDP solved as an integer program, the state is binary:
 // the flows into the sink, and those out of the source, which would else
 // be free to mix states whenever the operators allow it
 if( f_future && ( ! f_inner ) && ( ! ( c && ( c->value() == 1 ) ) ) )
  for( Index v = 0 ; v < get_NVars() ; ++v )
   for( Index d = 0 ; d < v_Domain[ v ] ; ++d ) {
    get_end_state_var( v , d )->set_type( ColVariable::kBinary , eNoMod );
    if( f_source )
     get_source_var( v , d )->set_type( ColVariable::kBinary , eNoMod );
    }

 AR |= HasVar;

 }  // end( PlanningBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_abstract_constraints( Configuration * stcc )
{
 if( AR & HasCns )  // the Constraint are there already
  return;           // nothing to do

 // the linking Constraint use the Variable of the sub-Block
 generate_abstract_variables();

 Block::generate_abstract_constraints();  // these of the sub-Block

 if( f_structure == kNoStructure ) {
  AR |= HasCns;
  return;
  }

 // the copy of the state, z_{v,d} = 0 for all the values of v but the
 // last, the sides being written by the BendersBFunction of the stage
 if( f_inner ) {
  v_scrow = & v_rstore.emplace_back( get_state_size() - get_NVars() );
  Index k = 0;
  for( Index v = 0 ; v < get_NVars() ; ++v )
   for( Index d = 0 ; d + 1 < v_Domain[ v ] ; ++d , ++k ) {
    LinearFunction::v_coeff_pair rc = { { get_source_var( v , d ) , 1.0 } };
    ( *v_scrow )[ k ].set_both( 0 , eNoMod );
    ( *v_scrow )[ k ].set_function( new LinearFunction( std::move( rc ) ) ,
				    eNoMod );
    }
  add_static_constraint( *v_scrow , "Copy" );
  v_rows.push_back( v_scrow );
  AR |= HasCns;
  return;
  }

 const Index no = get_NOps();
 const bool timed = is_timed();
 const bool star = ( f_structure == kStar );
 const Index T = timed ? f_horizon : 1;

 // the rows, by the Block they go to (0 for this one, p + 1 for the
 // sub-Block in position p, so that the order of the groups is the same in
 // every copy) and by kind
 enum { cLink = 0 , cPrevail , cStep , cCopy , cKinds };
 static const char * names[ cKinds ] = { "Link" , "Prevail" , "Step" ,
					  "Copy" };
 struct Row {
  LinearFunction::v_coeff_pair f_coeffs;
  double f_lhs;
  double f_rhs;
  };
 std::map< Index , std::array< std::vector< Row > , cKinds > > rows;

 // the key of the leaf Block of variable v in kStar, 0 for this one
 const auto leaf = [ & ]( Index v ) -> Index {
  return( ( star && ( v_leafblk[ v ] < Inf< Index >() ) ) ?
	  v_leafblk[ v ] + 1 : 0 );
  };

 for( Index t = 0 ; t < T ; ++t )
  for( Index o = 0 ; o < no ; ++o ) {
   auto x = v_x[ o + t * no ];

   // sum of the flows on the arcs of o in the graph of a factor, minus x:
   // = 0, or <= 0 if o may leave the factor as it is [see build_*_flow()];
   // with no time index, one row per label, written by its first operator
   // with the Variable of all of them
   for( Index i = 0 ; i < v_arcs[ o ].size() ; ++i ) {
    const auto & [ f , arcs ] = v_arcs[ o ][ i ];
    const std::vector< Index > * lab = timed ? nullptr
                                     : & v_lab[ f ][ v_labof[ o ][ i ] ];
    if( lab && ( lab->front() != o ) )
     continue;
    auto mcf = v_flow[ f ];
    const Index off = timed ? t * v_step_arcs[ f ] : 0;
    LinearFunction::v_coeff_pair coeffs;
    coeffs.reserve( arcs.size() + 1 );
    for( auto a : arcs )
     coeffs.emplace_back( mcf->i2p_x( a + off ) , 1.0 );
    if( lab )
     for( auto o2 : *lab )
      coeffs.emplace_back( v_x[ o2 ] , -1.0 );
    else
     coeffs.emplace_back( x , -1.0 );
    const double lhs = v_le[ o ][ i ] ? -Inf< double >() : 0;
    rows[ leaf( v_fvars[ f ].front() ) ][ cLink ].push_back(
					  { std::move( coeffs ) , lhs , 0 } );
    }

   if( ! timed )
    continue;

   // x_{o,t} <= the flow keeping w at d from t to t + 1, for each prevail
   // condition ( w , d ) of o, including the effects that change nothing;
   // in kStar, a leaf operator reads a value of the center from its copy
   const auto prevail = [ & ]( Index w , Index d ) {
    ColVariable * keep = v_flow[ w ]->i2p_x( v_keep[ w ][ d ] +
					     t * v_step_arcs[ w ] );
    Index home = leaf( w );
    if( star && ( ! home ) && ( v_owner[ o ] >= 0 ) ) {
     home = v_leafblk[ v_owner[ o ] ] + 1;
     keep = & v_rx[ copy_index( w , d , t ) ];
     }
    LinearFunction::v_coeff_pair coeffs( 2 );
    coeffs[ 0 ] = { x , 1.0 };
    coeffs[ 1 ] = { keep , -1.0 };
    rows[ home ][ cPrevail ].push_back( { std::move( coeffs ) ,
					  -Inf< double >() , 0 } );
    };

   for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
    prevail( w , d );
   for( const auto & e : v_Ops[ o ].f_effect )
    if( e.f_pre == int( e.f_post ) )
     prevail( e.f_var , e.f_post );
   }

 if( star ) {
  // one operator per step on the center: those of the master that change
  // it or change nothing [see the class comments]
  for( Index t = 0 ; t < T ; ++t ) {
   LinearFunction::v_coeff_pair coeffs;
   for( Index o = 0 ; o < no ; ++o )
    if( ( v_owner[ o ] < 0 ) && ( ! changes_leaves_only( o ) ) )
     coeffs.emplace_back( v_x[ o + t * no ] , 1.0 );
   if( ! coeffs.empty() )
    rows[ 0 ][ cStep ].push_back( { std::move( coeffs ) ,
					  -Inf< double >() , 1 } );
   }

  // the copies of the values of the center that the leaf operators read
  for( Index k = 0 ; k < v_copy.size() ; ++k ) {
   const auto [ w , d ] = v_copy[ k ];
   for( Index t = 0 ; t < T ; ++t ) {
    LinearFunction::v_coeff_pair coeffs( 2 );
    coeffs[ 0 ] = { & v_rx[ copy_index( w , d , t ) ] , 1.0 };
    coeffs[ 1 ] = { v_flow[ w ]->i2p_x( v_keep[ w ][ d ] +
					t * v_step_arcs[ w ] ) , -1.0 };
    rows[ 0 ][ cCopy ].push_back( { std::move( coeffs ) , 0 , 0 } );
    }
   }
  }

 generate_landmark_rows();
 generate_visit_rows();

 // the rows into their containers: those of this Block are its own, those
 // of a leaf are kept here and given to the leaf
 std::array< std::vector< FRowConstraint > * , cKinds > mine = {
  & v_link , & v_prevail , & v_rstep , & v_rcopy };
 for( auto & [ key , kinds ] : rows )
  for( int k = 0 ; k < cKinds ; ++k ) {
   Block * b = key ? v_Block[ key - 1 ] : nullptr;
   auto & rs = kinds[ k ];
   if( rs.empty() )
    continue;
   auto & cont = b ? v_rstore.emplace_back( rs.size() ) : *mine[ k ];
   cont.resize( rs.size() );
   for( Index i = 0 ; i < rs.size() ; ++i ) {
    cont[ i ].set_lhs( rs[ i ].f_lhs , eNoMod );
    cont[ i ].set_rhs( rs[ i ].f_rhs , eNoMod );
    auto lf = new LinearFunction( std::move( rs[ i ].f_coeffs ) );
    cont[ i ].set_function( lf , eNoMod );
    }
   if( b )
    static_cast< AbstractBlock * >( b )->add_static_constraint( cont ,
							       names[ k ] );
   else
    add_static_constraint( cont , names[ k ] );
   v_rows.push_back( & cont );
   }

 AR |= HasCns;

 }  // end( PlanningBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_objective( Configuration * objc )
{
 if( AR & HasObj )  // the Objective is there already
  return;           // nothing to do

 generate_abstract_variables();

 Block::generate_objective();  // these of the sub-Block

 AR |= HasObj;

 }  // end( PlanningBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

std::vector< double > PlanningBlock::get_counts( void ) const
{
 if( f_inner )
  return( f_inner->get_counts() );
 if( v_x.empty() )
  throw( std::logic_error( "PlanningBlock::get_counts: no structure or no "
			   "Variable" ) );

 const Index no = get_NOps();
 std::vector< double > cnt( no , 0 );
 for( Index i = 0 ; i < v_x.size() ; ++i )
  cnt[ i % no ] += v_x[ i ]->get_value();
 return( cnt );

 }  // end( PlanningBlock::get_counts )

/*--------------------------------------------------------------------------*/

std::vector< Block::Index > PlanningBlock::get_plan( void ) const
{
 if( f_inner )
  return( f_inner->get_plan() );
 if( ( ! is_timed() ) || v_x.empty() )
  throw( std::logic_error( "PlanningBlock::get_plan: the structure is not "
			   "over a horizon or there are no Variable" ) );

 const Index no = get_NOps();
 std::vector< Index > plan;
 for( Index t = 0 ; t < f_horizon ; ++t )
  for( Index o = 0 ; o < no ; ++o )
   if( v_x[ o + t * no ]->get_value() >= 0.5 )
    plan.push_back( o );
 return( plan );

 }  // end( PlanningBlock::get_plan )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::is_plan( const std::vector< Index > & plan ,
			     double * cost ) const
{
 auto s = v_Init;
 evaluate_axioms( s );
 double c = 0;
 for( auto o : plan ) {
  if( ! applicable( o , s ) )
   return( false );
  apply_op( o , s );
  c += v_Ops[ o ].f_cost;
  }

 if( ! is_goal( s ) )
  return( false );

 // the budgets
 if( ! v_Budget.empty() ) {
  std::vector< double > used( get_NOps() , 0 );
  for( auto o : plan )
   if( ++used[ o ] > v_Budget[ o ] )
    return( false );
  }

 if( cost )
  *cost = c;
 return( true );

 }  // end( PlanningBlock::is_plan )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_plan_solution( const std::vector< Index > & plan )
{
 static const std::string _prfx = "PlanningBlock::set_plan_solution: ";

 if( f_inner ) {
  f_inner->set_plan_solution( plan );
  return;
  }
 if( v_x.empty() )
  throw( std::logic_error( _prfx + "no structure or no Variable" ) );
 if( ! is_plan( plan ) )
  throw( std::invalid_argument( _prfx + "not a plan" ) );
 const bool timed = is_timed();
 if( timed && ( plan.size() > f_horizon ) )
  throw( std::invalid_argument( _prfx + "the plan is longer than the "
				"horizon" ) );

 const Index nf = v_flow.size();
 const Index no = get_NOps();

 std::vector< double > y( v_x.size() , 0 );
 std::vector< std::vector< double > > f( nf );
 for( Index i = 0 ; i < nf ; ++i )
  f[ i ].assign( v_flow[ i ]->get_NArcs() , 0 );

 // the arc of o in the graph of factor i leaving the node n at step 0,
 // into the node m with no time index (with conditional effects o may have
 // several arcs from n)
 const auto arc_from = [ & ]( Index o , Index i , Index n , Index m ) {
  for( const auto & [ g , arcs ] : v_arcs[ o ] )
   if( g == i )
    for( auto a : arcs )
     if( ( v_flow[ i ]->get_SN( a ) == n + 1 ) &&
	 ( timed || ( v_flow[ i ]->get_EN( a ) == m + 1 ) ) )
      return( a );
  throw( std::logic_error( _prfx + "no arc of an operator of the plan" ) );
  };

 // the states are the extended ones, from which apply_op() reads the
 // conditions; node_of() reads the derived variables at their defaults
 auto s = v_Init;
 evaluate_axioms( s );
 const Index T = timed ? f_horizon : plan.size();
 for( Index t = 0 ; t < T ; ++t ) {
  std::vector< bool > moved( nf , false );
  if( t < plan.size() ) {
   const Index o = plan[ t ];
   y[ timed ? o + t * no : o ] += 1;
   auto s2 = s;
   apply_op( o , s2 );
   for( const auto & [ i , arcs ] : v_arcs[ o ] ) {
    const Index cur = node_of( i , s );
    const Index nxt = node_of( i , s2 );
    if( timed ) {  // there is an arc also when the value stays the same
     f[ i ][ arc_from( o , i , cur , nxt ) + t * v_step_arcs[ i ] ] = 1;
     moved[ i ] = true;
     }
    else
     if( cur != nxt )
      f[ i ][ arc_from( o , i , cur , nxt ) ] += 1;
    }
   s = std::move( s2 );
   }
  if( timed )  // the other factors keep their value
   for( Index i = 0 ; i < nf ; ++i )
    if( ! moved[ i ] )
     f[ i ][ v_keep[ i ][ node_of( i , s ) ] + t * v_step_arcs[ i ] ] = 1;
  }

 // the arcs into the sinks, from the final states
 for( Index i = 0 ; i < nf ; ++i )
  f[ i ][ v_sink[ i ] + node_of( i , s ) ] = 1;

 // the arcs out of the sources, to the initial state
 for( Index i = 0 ; i < v_src.size() ; ++i )
  f[ i ][ v_src[ i ] + node_of( i , v_Init ) ] = 1;

 for( Index i = 0 ; i < y.size() ; ++i )
  v_x[ i ]->set_value( y[ i ] );
 for( Index i = 0 ; i < nf ; ++i )
  for( Index a = 0 ; a < f[ i ].size() ; ++a )
   v_flow[ i ]->i2p_x( a )->set_value( f[ i ][ a ] );

 // in kStar, the copies of the values of the center
 for( Index k = 0 ; k < v_copy.size() ; ++k ) {
  const auto [ w , d ] = v_copy[ k ];
  for( Index t = 0 ; t < f_horizon ; ++t )
   v_rx[ copy_index( w , d , t ) ].set_value(
		     f[ w ][ v_keep[ w ][ d ] + t * v_step_arcs[ w ] ] );
  }

 // the design Variable: the operators of the plan are built
 if( v_Z )
  for( Index o = 0 ; o < no ; ++o )
   ( *v_Z )[ o ].set_value( std::count( plan.begin() , plan.end() , o ) ? 1
			                                                 : 0 );

 // the Variable of the visit rows: y_{v,d} is 1 if a state of the plan has
 // v = d, \bar{y}_{v,d} if an operator of the plan sets v to d from
 // another value or from any
 if( v_yvis ) {
  std::set< std::pair< Index , Index > > seen , entered;
  auto st = v_Init;
  for( Index v = 0 ; v < get_NVars() ; ++v )
   seen.emplace( v , st[ v ] );
  for( auto o : plan ) {
   for( const auto & e : v_Ops[ o ].f_effect )
    if( e.f_pre != int( e.f_post ) )
     entered.emplace( e.f_var , e.f_post );
   apply_op( o , st );
   for( const auto & e : v_Ops[ o ].f_effect )
    seen.emplace( e.f_var , e.f_post );
   }
  for( Index k = 0 ; k < v_vvar.size() ; ++k ) {
   const auto & y = v_vvar[ k ];
   const auto & in = y.f_re ? entered : seen;
   ( *v_yvis )[ k ].set_value( in.count( { y.f_var , y.f_value } ) ? 1 : 0 );
   }
  }
 }  // end( PlanningBlock::set_plan_solution )

/*--------------------------------------------------------------------------*/

Solution * PlanningBlock::get_Solution( Configuration * solc , bool emptys )
{
 auto c = dynamic_cast< SimpleConfiguration< int > * >( solc );
 if( ( ! c ) && f_BlockConfig )
  c = dynamic_cast< SimpleConfiguration< int > * >(
			    f_BlockConfig->f_solution_Configuration );

 Solution * sol;
 switch( c ? c->value() : 0 ) {
  case( 1 ): sol = new RowConstraintSolution; break;
  case( 2 ): sol = new ColRowSolution; break;
  default:   sol = new ColVariableSolution;
  }
 if( ! emptys )
  sol->read( this );
 return( sol );

 }  // end( PlanningBlock::get_Solution )

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR CHANGING THE DATA -------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_init( MF_int_sp NInit , Range rng ,
			      ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NVars() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_init( NInit , std::move( nms ) , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_init( MF_int_sp NInit , Subset && nms , bool ,
			      ModParam issueMod , ModParam issueAMod )
{
 set_init( NInit , std::move( nms ) , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_goal( MF_int_sp NGoal , Range rng ,
			      ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NVars() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_goal( NGoal , std::move( nms ) , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_goal( MF_int_sp NGoal , Subset && nms , bool ,
			      ModParam issueMod , ModParam issueAMod )
{
 set_goal( NGoal , std::move( nms ) , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_costs( MF_dbl_sp NCost , Range rng ,
			       ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_costs( NCost , std::move( nms ) , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_costs( MF_dbl_sp NCost , Subset && nms , bool ,
			       ModParam issueMod , ModParam issueAMod )
{
 set_costs( NCost , std::move( nms ) , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::open_ops( Range rng , ModParam issueMod ,
			      ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_available( std::move( nms ) , true , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::open_ops( Subset && nms , bool , ModParam issueMod ,
			      ModParam issueAMod )
{
 set_available( std::move( nms ) , true , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::close_ops( Range rng , ModParam issueMod ,
			       ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_available( std::move( nms ) , false , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::close_ops( Subset && nms , bool , ModParam issueMod ,
			       ModParam issueAMod )
{
 set_available( std::move( nms ) , false , nullptr , issueMod , issueAMod );
 }

void PlanningBlock::chg_design_costs( MF_dbl_sp NDCost , Range rng ,
				      ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_dcosts( NDCost , std::move( nms ) , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_design_costs( MF_dbl_sp NDCost , Subset && nms ,
				      bool , ModParam issueMod ,
				      ModParam issueAMod )
{
 set_dcosts( NDCost , std::move( nms ) , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_operator_budgets( MF_dbl_sp NBudget , Range rng ,
					  ModParam issueMod ,
					  ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 set_budgets( NBudget , std::move( nms ) , & rng , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_operator_budgets( MF_dbl_sp NBudget , Subset && nms ,
					  bool , ModParam issueMod ,
					  ModParam issueAMod )
{
 set_budgets( NBudget , std::move( nms ) , nullptr , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_dcosts( MF_dbl_sp NDCost , Subset && nms ,
				const Range * rng ,
				ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_dcosts( NDCost , Subset( nms ) , rng , issueMod , issueAMod );
 static const std::string _prfx = "PlanningBlock::chg_design_costs: ";

 if( v_DCost.empty() )
  throw( std::logic_error( _prfx + "the PlanningBlock has no design "
			   "costs" ) );
 if( NDCost.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"operators" ) );
 check_ops( nms , _prfx );

 Subset chg;
 std::vector< double > cst;
 for( Index i = 0 ; i < nms.size() ; ++i ) {
  if( ( ! ( NDCost[ i ] >= 0 ) ) || ( NDCost[ i ] == Inf< double >() ) )
   throw( std::invalid_argument( _prfx + "wrong design cost of operator " +
				 std::to_string( nms[ i ] ) ) );
  if( v_DCost[ nms[ i ] ] != NDCost[ i ] ) {
   chg.push_back( nms[ i ] );
   cst.push_back( NDCost[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) ) {
  for( Index i = 0 ; i < chg.size() ; ++i )
   v_DCost[ chg[ i ] ] = cst[ i ];

  // the coefficient of z_o, the ( NOps * T + o )-th of the Objective
  if( v_Z ) {
   const Index base = get_NOps() * ( is_timed() ? f_horizon : 1 );
   Subset idx;
   LinearFunction::Vec_FunctionValue coef( cst.begin() , cst.end() );
   for( auto o : chg )
    idx.push_back( base + o );
   auto lf = static_cast< LinearFunction * >( f_Yobj.get_function() );
   lf->modify_coefficients( std::move( coef ) , std::move( idx ) , false ,
			    un_ModBlock( issueAMod ) );
   }
  }

 issue_mod( PlanningBlockMod::eChgDesign , std::move( chg ) , rng ,
	    issueMod );

 }  // end( PlanningBlock::set_dcosts )

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_available( MF_int_sp NAvail , Range rng ,
				   ModParam issueMod , ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NOps() );
 if( rng.second <= rng.first )
  return;
 Subset nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 chg_available( NAvail , std::move( nms ) , true , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_available( MF_int_sp NAvail , Subset && nms , bool ,
				   ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "PlanningBlock::chg_available: ";

 if( NAvail.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"operators" ) );
 check_ops( nms , _prfx );

 // the operators to enable and those to disable, all checked first
 Subset opn , cls;
 for( Index h = 0 ; h < nms.size() ; ++h )
  if( NAvail[ h ] == 1 )
   opn.push_back( nms[ h ] );
  else
   if( NAvail[ h ] == 0 )
    cls.push_back( nms[ h ] );
   else
    throw( std::invalid_argument( _prfx + "the availability of operator " +
				  std::to_string( nms[ h ] ) +
				  " is neither 0 nor 1" ) );

 set_available( std::move( opn ) , true , nullptr , issueMod , issueAMod );
 set_available( std::move( cls ) , false , nullptr , issueMod , issueAMod );

 }  // end( PlanningBlock::chg_available )

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR READING THE DATA BACK --------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// writes f( i ) into out[ h ] for the h-th index i of the Range, checking
/// both the Range against n and the span against the Range

template< class T , class F >
void read_back( std::span< T > out , Block::Range rng , Block::Index n ,
		F f , const char * who )
{
 if( rng.second > n )
  throw( std::invalid_argument( std::string( who ) + ": index out of "
				"range" ) );
 if( rng.second <= rng.first )
  return;
 if( out.size() < rng.second - rng.first )
  throw( std::invalid_argument( std::string( who ) + ": the span is "
				"shorter than the Range" ) );
 for( auto i = rng.first ; i < rng.second ; ++i )
  out[ i - rng.first ] = f( i );
 }

/// the same for the h-th index of the Subset

template< class T , class F >
void read_back( std::span< T > out , Block::c_Subset & nms , Block::Index n ,
		F f , const char * who )
{
 if( out.size() < nms.size() )
  throw( std::invalid_argument( std::string( who ) + ": the span is "
				"shorter than the Subset" ) );
 for( Block::Index h = 0 ; h < nms.size() ; ++h ) {
  if( nms[ h ] >= n )
   throw( std::invalid_argument( std::string( who ) + ": index out of "
				 "range" ) );
  out[ h ] = f( nms[ h ] );
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_init( MF_int_msp Init , Range rng ) const
{
 read_back( Init , rng , get_NVars() ,
	    [ this ]( Index v ) { return( int( v_Init[ v ] ) ); } ,
	    "PlanningBlock::get_init" );
 }

void PlanningBlock::get_init( MF_int_msp Init , c_Subset & nms , bool ) const
{
 read_back( Init , nms , get_NVars() ,
	    [ this ]( Index v ) { return( int( v_Init[ v ] ) ); } ,
	    "PlanningBlock::get_init" );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_goal( MF_int_msp Goal , Range rng ) const
{
 read_back( Goal , rng , get_NVars() ,
	    [ this ]( Index v ) { return( goal_of( v ) ); } ,
	    "PlanningBlock::get_goal" );
 }

void PlanningBlock::get_goal( MF_int_msp Goal , c_Subset & nms , bool ) const
{
 read_back( Goal , nms , get_NVars() ,
	    [ this ]( Index v ) { return( goal_of( v ) ); } ,
	    "PlanningBlock::get_goal" );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_costs( MF_dbl_msp Cost , Range rng ) const
{
 read_back( Cost , rng , get_NOps() ,
	    [ this ]( Index o ) { return( v_Ops[ o ].f_cost ); } ,
	    "PlanningBlock::get_costs" );
 }

void PlanningBlock::get_costs( MF_dbl_msp Cost , c_Subset & nms , bool )
 const
{
 read_back( Cost , nms , get_NOps() ,
	    [ this ]( Index o ) { return( v_Ops[ o ].f_cost ); } ,
	    "PlanningBlock::get_costs" );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_design_costs( MF_dbl_msp DCost , Range rng ) const
{
 read_back( DCost , rng , get_NOps() ,
	    [ this ]( Index o ) {
	     return( v_DCost.empty() ? 0.0 : v_DCost[ o ] ); } ,
	    "PlanningBlock::get_design_costs" );
 }

void PlanningBlock::get_design_costs( MF_dbl_msp DCost , c_Subset & nms ,
				      bool ) const
{
 read_back( DCost , nms , get_NOps() ,
	    [ this ]( Index o ) {
	     return( v_DCost.empty() ? 0.0 : v_DCost[ o ] ); } ,
	    "PlanningBlock::get_design_costs" );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_operator_budgets( MF_dbl_msp Budget , Range rng )
 const
{
 read_back( Budget , rng , get_NOps() ,
	    [ this ]( Index o ) { return( get_operator_budget( o ) ); } ,
	    "PlanningBlock::get_operator_budgets" );
 }

void PlanningBlock::get_operator_budgets( MF_dbl_msp Budget ,
					  c_Subset & nms , bool ) const
{
 read_back( Budget , nms , get_NOps() ,
	    [ this ]( Index o ) { return( get_operator_budget( o ) ); } ,
	    "PlanningBlock::get_operator_budgets" );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::get_available( MF_int_msp Avail , Range rng ) const
{
 read_back( Avail , rng , get_NOps() ,
	    [ this ]( Index o ) { return( v_Avail[ o ] ? 1 : 0 ); } ,
	    "PlanningBlock::get_available" );
 }

void PlanningBlock::get_available( MF_int_msp Avail , c_Subset & nms ,
				   bool ) const
{
 read_back( Avail , nms , get_NOps() ,
	    [ this ]( Index o ) { return( v_Avail[ o ] ? 1 : 0 ); } ,
	    "PlanningBlock::get_available" );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- Methods for checking the Block ----------------------*/
/*--------------------------------------------------------------------------*/

bool PlanningBlock::is_feasible( bool useabstract , Configuration * fsbc )
{
 if( f_structure == kNoStructure )
  return( true );

 double tol = 1e-6;
 if( auto c = dynamic_cast< SimpleConfiguration< double > * >( fsbc ) )
  tol = c->value();

 if( ! Block::is_feasible( useabstract ) )
  return( false );

 const auto check = [ tol ]( auto * rows ) {
  if( rows )
   for( auto & r : *rows ) {
    r.compute();
    if( r.abs_viol() > tol )
     return( false );
    }
  return( true );
  };

 for( auto rows : v_rows )
  if( ! check( rows ) )
   return( false );
 return( check( v_UB ) );

 }  // end( PlanningBlock::is_feasible )

/*--------------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::copy_into( PlanningBlock * pb ) const
{
 auto ops = v_Ops;
 pb->load( std::vector< Index >( v_Domain ) , std::vector< Index >( v_Init ) ,
	   std::vector< Prevail >( v_Goal ) , std::move( ops ) ,
	   std::vector< int >( v_Layer ) , std::vector< Axiom >( v_Axioms ) );
 pb->v_Avail = v_Avail;
 pb->v_DCost = v_DCost;
 pb->v_Budget = v_Budget;
 pb->f_future = f_future;
 pb->f_scopy = f_scopy;
 pb->f_source = f_source;
 pb->f_gpen = f_gpen;
 pb->f_sys = f_sys;
 pb->f_lcomb = f_lcomb;
 pb->v_groups_set = v_groups_set;
 pb->v_center_set = v_center_set;
 pb->f_structure = f_structure;
 pb->f_horizon = f_horizon;
 pb->f_bound = f_bound;
 pb->f_lmrows = f_lmrows;
 pb->f_visits = f_visits;
 pb->f_cover = f_cover;
 pb->f_h2 = f_h2;
 pb->f_h2time = f_h2time;
 pb->f_h2mem = f_h2mem;
 pb->f_pruned = f_pruned;
 pb->v_orig = v_orig;
 pb->v_pruned = v_pruned;
 pb->f_h2mutex = f_h2mutex;
 pb->f_h2unr = f_h2unr;
 pb->f_h2dis = f_h2dis;
 pb->f_bisim = f_bisim;
 pb->f_pairs = f_pairs;
 pb->f_peps = f_peps;
 pb->f_h2mx = f_h2mx;
 if( f_structure != kNoStructure )
  pb->build_structure();

 }  // end( PlanningBlock::copy_into )

/*--------------------------------------------------------------------------*/

Block * PlanningBlock::get_R3_Block( Configuration * r3bc , Block * base ,
				     Block * father )
{
 if( r3bc )
  throw( std::invalid_argument( "PlanningBlock::get_R3_Block: the only R3 "
				"Block is the copy, with no Configuration" ) );

 PlanningBlock * pb;
 if( base ) {
  pb = dynamic_cast< PlanningBlock * >( base );
  if( ! pb )
   throw( std::invalid_argument( "PlanningBlock::get_R3_Block: base is not "
				 "a PlanningBlock" ) );
  }
 else
  pb = new PlanningBlock( father );

 copy_into( pb );
 return( pb );

 }  // end( PlanningBlock::get_R3_Block )

/*--------------------------------------------------------------------------*/

PlanningBlock * PlanningBlock::get_configured_copy( void ) const
{
 auto pb = new PlanningBlock();
 try {
  copy_into( pb );
  }
 catch( ... ) {
  delete pb;
  throw;
  }
 if( f_BlockConfig )
  pb->f_BlockConfig = f_BlockConfig->clone();
 return( pb );

 }  // end( PlanningBlock::get_configured_copy )

/*--------------------------------------------------------------------------*/

namespace {

/// what of the solution is mapped: 1 the primal alone, 2 the dual alone,
/// 3 both [see PlanningBlock::map_back_solution()]

int what_to_map( Configuration * solc , const BlockConfig * bc )
{
 auto c = dynamic_cast< SimpleConfiguration< int > * >( solc );
 if( ( ! c ) && bc )
  c = dynamic_cast< SimpleConfiguration< int > * >(
					     bc->f_solution_Configuration );
 const int w = c ? c->value() : 0;
 return( ( w == 1 ) || ( w == 2 ) ? w : 3 );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PlanningBlock::map_back_solution( Block * R3B , Configuration * r3bc ,
				       Configuration * solc )
{
 static const std::string _prfx = "PlanningBlock::map_back_solution: ";

 auto pb = dynamic_cast< PlanningBlock * >( R3B );
 if( ( ! pb ) || r3bc )
  throw( std::invalid_argument( _prfx + "R3B is not the copy" ) );
 if( ( pb->v_x.size() != v_x.size() ) ||
     ( pb->v_flow.size() != v_flow.size() ) ||
     ( pb->v_rows.size() != v_rows.size() ) )
  throw( std::logic_error( _prfx + "the two PlanningBlock do not have the "
			   "same structure and abstract representation" ) );

 const int w = what_to_map( solc , f_BlockConfig );

 // the MCFBlock map their own flows and potentials
 for( Index i = 0 ; i < v_flow.size() ; ++i )
  v_flow[ i ]->map_back_solution( pb->v_flow[ i ] , nullptr , solc );

 if( w & 1 ) {
  for( Index i = 0 ; i < v_x.size() ; ++i )
   if( ! v_x[ i ]->is_fixed() )
    v_x[ i ]->set_value( pb->v_x[ i ]->get_value() );
  for( Index i = 0 ; i < v_rx.size() ; ++i )
   v_rx[ i ].set_value( pb->v_rx[ i ].get_value() );
  if( v_yvis && pb->v_yvis && ( v_yvis->size() == pb->v_yvis->size() ) )
   for( Index k = 0 ; k < v_yvis->size() ; ++k )
    ( *v_yvis )[ k ].set_value( ( *pb->v_yvis )[ k ].get_value() );
  }

 if( w & 2 ) {
  for( Index k = 0 ; k < v_rows.size() ; ++k )
   for( Index i = 0 ; i < v_rows[ k ]->size() ; ++i )
    ( *v_rows[ k ] )[ i ].set_dual( ( *pb->v_rows[ k ] )[ i ].get_dual() );
  if( v_UB && pb->v_UB )
   for( Index o = 0 ; o < v_UB->size() ; ++o )
    ( *v_UB )[ o ].set_dual( ( *pb->v_UB )[ o ].get_dual() );
  // the landmark rows, when the two have the same landmarks
  if( v_lmset == pb->v_lmset ) {
   auto it = pb->v_lmrow.begin();
   for( auto & r : v_lmrow )
    r.set_dual( ( it++ )->get_dual() );
   }
  // the transport rows, when the two have the same ones
  if( v_tcut == pb->v_tcut ) {
   auto it = pb->v_trow.begin();
   for( auto & r : v_trow )
    r.set_dual( ( it++ )->get_dual() );
   }
  // the pair rows, when the two have the same ones
  if( std::equal( v_pcut.begin() , v_pcut.end() , pb->v_pcut.begin() ,
		  pb->v_pcut.end() , []( const auto & a , const auto & b ) {
		   return( ( a.f_vars == b.f_vars ) &&
			   ( a.f_coef == b.f_coef ) ); } ) ) {
   auto it = pb->v_prow.begin();
   for( auto & r : v_prow )
    r.set_dual( ( it++ )->get_dual() );
   }
  }
 }  // end( PlanningBlock::map_back_solution )

/*--------------------------------------------------------------------------*/

void PlanningBlock::map_forward_solution( Block * R3B , Configuration * r3bc ,
					  Configuration * solc )
{
 auto pb = dynamic_cast< PlanningBlock * >( R3B );
 if( ( ! pb ) || r3bc )
  throw( std::invalid_argument( "PlanningBlock::map_forward_solution: R3B "
				"is not the copy" ) );

 // the same as map_back_solution(), the other way round
 pb->map_back_solution( this , nullptr , solc );

 }  // end( PlanningBlock::map_forward_solution )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::map_forward_Modification( Block * R3B , c_p_Mod mod ,
					      Configuration * r3bc ,
					      ModParam issuePMod ,
					      ModParam issueAMod )
{
 auto pb = dynamic_cast< PlanningBlock * >( R3B );
 if( ( ! pb ) || r3bc )
  throw( std::invalid_argument( "PlanningBlock::map_forward_Modification: "
				"R3B is not the copy" ) );

 if( mod->concerns_Block() )  // an abstract Modification
  return( false );            // the physical one is mapped instead

 // a GroupModification, whose sub-Modification are mapped one by one in
 // the channels nested into those given
 if( auto gmod = dynamic_cast< const GroupModification * >( mod ) ) {
  auto iPM = make_par( par2mod( issuePMod ) ,
		       pb->open_channel( par2chnl( issuePMod ) ) );
  auto iPA = make_par( par2mod( issueAMod ) ,
		       pb->open_channel( par2chnl( issueAMod ) ) );
  bool ok = true;
  for( const auto & sub : gmod->sub_Modifications() )
   if( ! map_forward_Modification( pb , sub.get() , nullptr , iPM , iPA ) )
    ok = false;
  pb->close_channel( par2chnl( iPM ) );
  pb->close_channel( par2chnl( iPA ) );
  return( ok );
  }

 if( mod->get_Block() != this )  // a Modification of a sub-Block
  return( Block::map_forward_Modification( R3B , mod , r3bc , issuePMod ,
					   issueAMod ) );

 // the whole task again
 if( dynamic_cast< const NBModification * >( mod ) ) {
  copy_into( pb );
  return( true );
  }

 auto pmod = dynamic_cast< const PlanningBlockMod * >( mod );
 if( ! pmod )
  return( false );

 // the indices that have changed, out of the Range or the Subset
 Subset nms;
 if( auto rmod = dynamic_cast< const PlanningBlockRngdMod * >( pmod ) ) {
  nms.resize( rmod->rng().second - rmod->rng().first );
  std::iota( nms.begin() , nms.end() , rmod->rng().first );
  }
 else
  if( auto smod = dynamic_cast< const PlanningBlockSbstMod * >( pmod ) )
   nms = smod->nms();
  else
   return( false );

 // the current data of this PlanningBlock for them, which the copy takes
 const auto aPM = issuePMod;
 const auto aAM = un_ModBlock( issueAMod );
 switch( pmod->type() ) {
  case( PlanningBlockMod::eChgInit ): {
   std::vector< int > val( nms.size() );
   get_init( val , nms );
   pb->chg_init( val , std::move( nms ) , true , aPM , aAM );
   break;
   }
  case( PlanningBlockMod::eChgGoal ): {
   std::vector< int > val( nms.size() );
   get_goal( val , nms );
   pb->chg_goal( val , std::move( nms ) , true , aPM , aAM );
   break;
   }
  case( PlanningBlockMod::eChgCost ): {
   std::vector< double > val( nms.size() );
   get_costs( val , nms );
   pb->chg_costs( val , std::move( nms ) , true , aPM , aAM );
   break;
   }
  case( PlanningBlockMod::eChgDesign ): {
   std::vector< double > val( nms.size() );
   get_design_costs( val , nms );
   pb->chg_design_costs( val , std::move( nms ) , true , aPM , aAM );
   break;
   }
  case( PlanningBlockMod::eChgBudget ): {
   std::vector< double > val( nms.size() );
   get_operator_budgets( val , nms );
   pb->chg_operator_budgets( val , std::move( nms ) , true , aPM , aAM );
   break;
   }
  case( PlanningBlockMod::eOpenOps ):
  case( PlanningBlockMod::eCloseOps ): {
   // the availability now, whichever the Modification says
   Subset opn , cls;
   for( auto o : nms )
    ( v_Avail[ o ] ? opn : cls ).push_back( o );
   pb->open_ops( std::move( opn ) , true , aPM , aAM );
   pb->close_ops( std::move( cls ) , true , aPM , aAM );
   break;
   }
  default:
   return( false );
  }
 return( true );

 }  // end( PlanningBlock::map_forward_Modification )

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS FACTORY ---------------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::static_initialization( void )
{
 // the methods are registered only at the first call, the method being
 // called again for each derived class that does not redefine it [see
 // Block::static_initialization()]
 static bool registered = false;
 if( registered )
  return;
 registered = true;

 using PB = PlanningBlock;

 register_method< PB , MF_int_sp , Range >( "PlanningBlock::chg_init" ,
					    & PB::chg_init );
 register_method< PB , MF_int_sp , Subset && , bool >(
					   "PlanningBlock::chg_init" ,
					   & PB::chg_init );
 register_method< PB , MF_int_sp , Range >( "PlanningBlock::chg_goal" ,
					    & PB::chg_goal );
 register_method< PB , MF_int_sp , Subset && , bool >(
					   "PlanningBlock::chg_goal" ,
					   & PB::chg_goal );
 register_method< PB , MF_dbl_sp , Range >( "PlanningBlock::chg_costs" ,
					    & PB::chg_costs );
 register_method< PB , MF_dbl_sp , Subset && , bool >(
					   "PlanningBlock::chg_costs" ,
					   & PB::chg_costs );
 register_method< PB , Range >( "PlanningBlock::open_ops" ,
				& PB::open_ops );
 register_method< PB , Subset && , bool >( "PlanningBlock::open_ops" ,
					   & PB::open_ops );
 register_method< PB , Range >( "PlanningBlock::close_ops" ,
				& PB::close_ops );
 register_method< PB , Subset && , bool >( "PlanningBlock::close_ops" ,
					   & PB::close_ops );
 register_method< PB , MF_dbl_sp , Range >(
				    "PlanningBlock::chg_design_costs" ,
				    & PB::chg_design_costs );
 register_method< PB , MF_dbl_sp , Subset && , bool >(
				    "PlanningBlock::chg_design_costs" ,
				    & PB::chg_design_costs );
 register_method< PB , MF_dbl_msp , Range >(
				    "PlanningBlock::get_design_costs" ,
				    & PB::get_design_costs );
 register_method< PB , MF_dbl_msp , c_Subset & , bool >(
				    "PlanningBlock::get_design_costs" ,
				    & PB::get_design_costs );
 register_method< PB , MF_dbl_sp , Range >(
				    "PlanningBlock::chg_operator_budgets" ,
				    & PB::chg_operator_budgets );
 register_method< PB , MF_dbl_sp , Subset && , bool >(
				    "PlanningBlock::chg_operator_budgets" ,
				    & PB::chg_operator_budgets );
 register_method< PB , MF_dbl_msp , Range >(
				    "PlanningBlock::get_operator_budgets" ,
				    & PB::get_operator_budgets );
 register_method< PB , MF_dbl_msp , c_Subset & , bool >(
				    "PlanningBlock::get_operator_budgets" ,
				    & PB::get_operator_budgets );
 register_method< PB , MF_int_sp , Range >( "PlanningBlock::chg_available" ,
					    & PB::chg_available );
 register_method< PB , MF_int_sp , Subset && , bool >(
					   "PlanningBlock::chg_available" ,
					   & PB::chg_available );

 register_method< PB , MF_int_msp , Range >( "PlanningBlock::get_init" ,
					     & PB::get_init );
 register_method< PB , MF_int_msp , c_Subset & , bool >(
					   "PlanningBlock::get_init" ,
					   & PB::get_init );
 register_method< PB , MF_int_msp , Range >( "PlanningBlock::get_goal" ,
					     & PB::get_goal );
 register_method< PB , MF_int_msp , c_Subset & , bool >(
					   "PlanningBlock::get_goal" ,
					   & PB::get_goal );
 register_method< PB , MF_dbl_msp , Range >( "PlanningBlock::get_costs" ,
					     & PB::get_costs );
 register_method< PB , MF_dbl_msp , c_Subset & , bool >(
					   "PlanningBlock::get_costs" ,
					   & PB::get_costs );
 register_method< PB , MF_int_msp , Range >( "PlanningBlock::get_available" ,
					     & PB::get_available );
 register_method< PB , MF_int_msp , c_Subset & , bool >(
					   "PlanningBlock::get_available" ,
					   & PB::get_available );

 }  // end( PlanningBlock::static_initialization )

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF PlanningBlockChange -------------------*/
/*--------------------------------------------------------------------------*/

Change * PlanningBlockChange::apply( Block * block , bool doUndo ,
				     ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "PlanningBlockChange::apply: ";
 using PBM = PlanningBlockMod;

 auto pb = dynamic_cast< PlanningBlock * >( block );
 if( ! pb )
  throw( std::invalid_argument( _prfx + "the Block is not a PlanningBlock" ) );
 const bool data = ( f_type == PBM::eChgInit ) ||
                   ( f_type == PBM::eChgGoal ) ||
                   ( f_type == PBM::eChgCost ) ||
                   ( f_type == PBM::eChgDesign ) ||
                   ( f_type == PBM::eChgBudget );
 if( ( ! data ) && ( f_type != PBM::eOpenOps ) &&
     ( f_type != PBM::eCloseOps ) )
  throw( std::invalid_argument( _prfx + "wrong type " +
				std::to_string( f_type ) ) );
 if( data && ( f_values.size() != f_nms.size() ) )
  throw( std::invalid_argument( _prfx + std::to_string( f_values.size() ) +
				" values for " + std::to_string( f_nms.size() )
				+ " indices" ) );

 // the old data, read before anything changes (which also checks the
 // indices); the integer data must be integer
 std::vector< int > ival;
 std::vector< double > old( f_nms.size() );
 Block::Subset flip;  // the operators whose availability changes
 switch( f_type ) {
  case( PBM::eChgInit ):
  case( PBM::eChgGoal ): {
   std::vector< int > o( f_nms.size() );
   if( f_type == PBM::eChgInit )
    pb->get_init( o , f_nms );
   else
    pb->get_goal( o , f_nms );
   old.assign( o.begin() , o.end() );
   for( auto v : f_values ) {
    if( v != std::floor( v ) )
     throw( std::invalid_argument( _prfx + "a value is not integer" ) );
    ival.push_back( int( v ) );
    }
   break;
   }
  case( PBM::eChgCost ):
   pb->get_costs( old , f_nms );
   break;
  case( PBM::eChgDesign ):
   pb->get_design_costs( old , f_nms );
   break;
  case( PBM::eChgBudget ):
   pb->get_operator_budgets( old , f_nms );
   break;
  default: {
   std::vector< int > a( f_nms.size() );
   pb->get_available( a , f_nms );
   for( Block::Index h = 0 ; h < f_nms.size() ; ++h )
    if( bool( a[ h ] ) != ( f_type == PBM::eOpenOps ) )
     flip.push_back( f_nms[ h ] );
   }
  }

 Change * undo = nullptr;
 if( doUndo ) {
  if( data )
   undo = new PlanningBlockChange( f_type , Block::Subset( f_nms ) ,
				   std::move( old ) );
  else
   undo = new PlanningBlockChange( f_type == PBM::eOpenOps ? PBM::eCloseOps
				                         : PBM::eOpenOps ,
				   Block::Subset( flip ) );
  }

 try {
  switch( f_type ) {
   case( PBM::eChgInit ):
    pb->chg_init( ival , Block::Subset( f_nms ) , false , issueMod ,
		  issueAMod );
    break;
   case( PBM::eChgGoal ):
    pb->chg_goal( ival , Block::Subset( f_nms ) , false , issueMod ,
		  issueAMod );
    break;
   case( PBM::eChgCost ):
    pb->chg_costs( f_values , Block::Subset( f_nms ) , false , issueMod ,
		   issueAMod );
    break;
   case( PBM::eChgDesign ):
    pb->chg_design_costs( f_values , Block::Subset( f_nms ) , false ,
			  issueMod , issueAMod );
    break;
   case( PBM::eChgBudget ):
    pb->chg_operator_budgets( f_values , Block::Subset( f_nms ) , false ,
			      issueMod , issueAMod );
    break;
   case( PBM::eOpenOps ):
    pb->open_ops( Block::Subset( f_nms ) , false , issueMod , issueAMod );
    break;
   default:
    pb->close_ops( Block::Subset( f_nms ) , false , issueMod , issueAMod );
   }
  }
 catch( ... ) {
  delete undo;
  throw;
  }

 return( undo );

 }  // end( PlanningBlockChange::apply )

/*--------------------------------------------------------------------------*/

void PlanningBlockChange::deserialize( const netCDF::NcGroup & group )
{
 auto ftype = group.getAtt( "PlanningBlockChange_type" );
 if( ftype.isNull() )
  throw( std::invalid_argument( "PlanningBlockChange::deserialize: no "
				"type" ) );
 ftype.getValues( & f_type );

 f_nms.clear();
 f_values.clear();
 const auto ni = group.getDim( "NumIndex" );
 if( ni.isNull() )
  return;
 f_nms.resize( ni.getSize() );
 group.getVar( "Index" ).getVar( f_nms.data() );
 const auto val = group.getVar( "Value" );
 if( ! val.isNull() ) {
  f_values.resize( ni.getSize() );
  val.getVar( f_values.data() );
  }
 }  // end( PlanningBlockChange::deserialize )

/*--------------------------------------------------------------------------*/

void PlanningBlockChange::serialize( netCDF::NcGroup & group ) const
{
 Change::serialize( group );
 group.putAtt( "PlanningBlockChange_type" , netCDF::NcInt() , f_type );
 if( f_nms.empty() )  // a dimension of size 0 would be unlimited
  return;
 const auto ni = group.addDim( "NumIndex" , f_nms.size() );
 group.addVar( "Index" , netCDF::NcUint() , ni ).putVar( f_nms.data() );
 if( ! f_values.empty() )
  group.addVar( "Value" , netCDF::NcDouble() , ni ).putVar(
							    f_values.data() );
 }  // end( PlanningBlockChange::serialize )

/*--------------------------------------------------------------------------*/
/*---------- METHODS FOR LOADING, PRINTING & SAVING THE PlanningBlock ------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::serialize( netCDF::NcGroup & group ) const
{
 Block::serialize( group );

 const Index nv = get_NVars();
 const Index no = get_NOps();
 std::vector< int > dom( v_Domain.begin() , v_Domain.end() );
 std::vector< int > init( v_Init.begin() , v_Init.end() );
 std::vector< int > gvar , gval;
 for( const auto & [ v , d ] : v_Goal ) {
  gvar.push_back( v );
  gval.push_back( d );
  }
 std::vector< double > cost( no );
 std::vector< int > avail( no ) , pst( no ) , est( no );
 std::vector< int > pvar , pval , evar , epre , epost , cst , cvar , cval;
 for( Index o = 0 ; o < no ; ++o ) {
  cost[ o ] = v_Ops[ o ].f_cost;
  avail[ o ] = v_Avail[ o ];
  pst[ o ] = pvar.size();
  est[ o ] = evar.size();
  for( const auto & [ w , d ] : v_Ops[ o ].f_prevail ) {
   pvar.push_back( w );
   pval.push_back( d );
   }
  for( const auto & e : v_Ops[ o ].f_effect ) {
   evar.push_back( e.f_var );
   epre.push_back( e.f_pre );
   epost.push_back( e.f_post );
   cst.push_back( cvar.size() );
   for( const auto & [ w , d ] : e.f_cond ) {
    cvar.push_back( w );
    cval.push_back( d );
    }
   }
  }

 // a dimension of size 0 would be unlimited: an empty one is left out,
 // and deserialize() reads it as 0
 const auto add = [ & ]( const char * name , Index n ) {
  return( n ? group.addDim( name , n ) : netCDF::NcDim() );
  };
 const auto dv = add( "NumVars" , nv );
 const auto dg = add( "NumGoals" , gvar.size() );
 const auto dop = add( "NumOperators" , no );
 const auto dp = add( "NumPrevails" , pvar.size() );
 const auto de = add( "NumEffects" , evar.size() );

 put_vector( group , "Domain" , netCDF::NcInt() , dv , dom );
 put_vector( group , "Init" , netCDF::NcInt() , dv , init );
 put_vector( group , "GoalVar" , netCDF::NcInt() , dg , gvar );
 put_vector( group , "GoalVal" , netCDF::NcInt() , dg , gval );
 put_vector( group , "Cost" , netCDF::NcDouble() , dop , cost );
 put_vector( group , "Available" , netCDF::NcInt() , dop , avail );
 put_vector( group , "DesignCost" , netCDF::NcDouble() , dop , v_DCost );
 if( std::any_of( v_Budget.begin() , v_Budget.end() ,
		  []( double b ) { return( b < Inf< double >() ); } ) )
  put_vector( group , "Budget" , netCDF::NcDouble() , dop , v_Budget );
 put_vector( group , "PrevailStart" , netCDF::NcInt() , dop , pst );
 put_vector( group , "EffectStart" , netCDF::NcInt() , dop , est );
 put_vector( group , "PrevailVar" , netCDF::NcInt() , dp , pvar );
 put_vector( group , "PrevailVal" , netCDF::NcInt() , dp , pval );
 put_vector( group , "EffectVar" , netCDF::NcInt() , de , evar );
 put_vector( group , "EffectPre" , netCDF::NcInt() , de , epre );
 put_vector( group , "EffectPost" , netCDF::NcInt() , de , epost );

 // the conditions of the effects, only if some effect has one
 if( ! cvar.empty() ) {
  const auto dc = group.addDim( "NumEffectConds" , cvar.size() );
  put_vector( group , "EffectCondStart" , netCDF::NcInt() , de , cst );
  put_vector( group , "EffectCondVar" , netCDF::NcInt() , dc , cvar );
  put_vector( group , "EffectCondVal" , netCDF::NcInt() , dc , cval );
  }

 // the layers, only if some variable is derived, and the axioms, if any,
 // their bodies only if some is not empty
 if( ! v_Layer.empty() ) {
  put_vector( group , "Layer" , netCDF::NcInt() , dv , v_Layer );
  std::vector< int > avar , aval , ast , acvar , acval;
  for( const auto & ax : v_Axioms ) {
   avar.push_back( ax.f_var );
   aval.push_back( ax.f_value );
   ast.push_back( acvar.size() );
   for( const auto & [ w , d ] : ax.f_body ) {
    acvar.push_back( w );
    acval.push_back( d );
    }
   }
  if( ! avar.empty() ) {
   const auto da = group.addDim( "NumAxioms" , avar.size() );
   put_vector( group , "AxiomVar" , netCDF::NcInt() , da , avar );
   put_vector( group , "AxiomValue" , netCDF::NcInt() , da , aval );
   if( ! acvar.empty() ) {
    const auto dac = group.addDim( "NumAxiomConds" , acvar.size() );
    put_vector( group , "AxiomCondStart" , netCDF::NcInt() , da , ast );
    put_vector( group , "AxiomCondVar" , netCDF::NcInt() , dac , acvar );
    put_vector( group , "AxiomCondVal" , netCDF::NcInt() , dac , acval );
    }
   }
  }

 // the future cost, if asked for
 if( f_future )
  group.putAtt( "FutureCost" , netCDF::NcInt() , 1 );
 if( f_scopy )
  group.putAtt( "StateCopy" , netCDF::NcInt() , 1 );
 if( f_gpen > 0 )
  group.putAtt( "GoalPenalty" , netCDF::NcDouble() , f_gpen );
 if( f_sys > 0 )
  group.putAtt( "SystematicGroups" , netCDF::NcInt() , int( f_sys ) );
 if( f_lcomb )
  group.putAtt( "LabelCombination" , netCDF::NcInt() , 1 );

 // the structure, if any: its type and its number (the horizon, or the
 // bound on the optimal cost)
 if( f_structure != kNoStructure ) {
  group.putAtt( "Structure" , netCDF::NcInt() , f_structure );
  group.putAtt( "StructureValue" , netCDF::NcDouble() ,
		is_timed() ? double( f_horizon ) : f_bound );
  }

 // the groups of kGroups and the center of kStar, if they were set
 if( ! v_groups_set.empty() ) {
  std::vector< int > gst , gvr;
  for( const auto & g : v_groups_set ) {
   gst.push_back( gvr.size() );
   gvr.insert( gvr.end() , g.begin() , g.end() );
   }
  const auto dgr = group.addDim( "NumGroups" , gst.size() );
  const auto dgv = group.addDim( "NumGroupVars" , gvr.size() );
  put_vector( group , "GroupStart" , netCDF::NcInt() , dgr , gst );
  put_vector( group , "GroupVar" , netCDF::NcInt() , dgv , gvr );
  }
 if( ! v_center_set.empty() ) {
  std::vector< int > cen( v_center_set.begin() , v_center_set.end() );
  const auto dce = group.addDim( "NumCenter" , cen.size() );
  put_vector( group , "Center" , netCDF::NcInt() , dce , cen );
  }

 }  // end( PlanningBlock::serialize )

/*--------------------------------------------------------------------------*/

void PlanningBlock::print( std::ostream & output , char vlvl ) const
{
 output << "PlanningBlock with " << get_NVars() << " variables and "
	<< get_NOps() << " operators" << std::endl;
 if( ! vlvl )
  return;

 output << "domains:";
 for( auto d : v_Domain )
  output << " " << d;
 output << std::endl << "initial state:";
 for( auto s : v_Init )
  output << " " << s;
 output << std::endl << "goal:";
 for( const auto & [ v , d ] : v_Goal )
  output << " " << v << "=" << d;
 output << std::endl;
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  const auto & op = v_Ops[ o ];
  output << o << " " << op.f_name << ", cost " << op.f_cost;
  if( ! v_Avail[ o ] )
   output << ", disabled";
  output << ", prevail:";
  for( const auto & [ w , d ] : op.f_prevail )
   output << " " << w << "=" << d;
  output << ", effects:";
  for( const auto & e : op.f_effect ) {
   output << " ";
   if( ! e.f_cond.empty() ) {
    output << "[";
    for( Index k = 0 ; k < e.f_cond.size() ; ++k )
     output << ( k ? "," : "" ) << e.f_cond[ k ].first << "="
	    << e.f_cond[ k ].second;
    output << "]";
    }
   output << e.f_var << ":" << e.f_pre << "->" << e.f_post;
   }
  output << std::endl;
  }
 if( v_Layer.empty() )
  return;
 output << "layers:";
 for( auto l : v_Layer )
  output << " " << l;
 output << std::endl;
 for( const auto & ax : v_Axioms ) {
  output << "axiom " << ax.f_var << "=" << ax.f_value << " if";
  for( const auto & [ w , d ] : ax.f_body )
   output << " " << w << "=" << d;
  output << std::endl;
  }
 }  // end( PlanningBlock::print )

/*--------------------------------------------------------------------------*/

void PlanningBlock::write_sas( std::ostream & output , double scale ) const
{
 static const std::string _prfx = "PlanningBlock::write_sas: ";

 // the costs first, so that nothing is written if one is not integer
 std::vector< long > cost( get_NOps() );
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  const double c = v_Ops[ o ].f_cost * scale;
  if( std::abs( c - std::round( c ) ) >
      1e-9 * std::max( 1.0 , std::abs( c ) ) )
   throw( std::invalid_argument( _prfx + "the cost of operator " +
				 std::to_string( o ) + " times the scale "
				 "is not integer" ) );
  cost[ o ] = std::lround( c );
  }

 // the format has no budgets: those of 0 leave the operator out, and a
 // positive one cannot be written
 const auto out = [ this ]( Index o ) {
  return( ( ! v_Avail[ o ] ) || ( get_operator_budget( o ) == 0 ) );
  };
 for( Index o = 0 ; o < get_NOps() ; ++o )
  if( ( ! out( o ) ) && ( get_operator_budget( o ) < Inf< double >() ) )
   throw( std::invalid_argument( _prfx + "operator " + std::to_string( o ) +
				 " has a positive finite budget" ) );
 Index nout = 0;
 for( Index o = 0 ; o < get_NOps() ; ++o )
  nout += out( o ) ? 1 : 0;

 output << "begin_version\n3\nend_version\nbegin_metric\n1\nend_metric\n"
	<< get_NVars() << "\n";
 for( Index v = 0 ; v < get_NVars() ; ++v ) {
  output << "begin_variable\nvar" << v << "\n" << get_layer( v ) << "\n"
	 << v_Domain[ v ] << "\n";
  for( Index d = 0 ; d < v_Domain[ v ] ; ++d )
   output << "Atom v" << v << "=" << d << "()\n";
  output << "end_variable\n";
  }
 output << "0\nbegin_state\n";
 for( auto s : v_Init )
  output << s << "\n";
 output << "end_state\nbegin_goal\n" << v_Goal.size() << "\n";
 for( const auto & [ v , d ] : v_Goal )
  output << v << " " << d << "\n";
 output << "end_goal\n" << get_NOps() - nout << "\n";
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  if( out( o ) )
   continue;
  const auto & op = v_Ops[ o ];
  output << "begin_operator\no" << o << "\n" << op.f_prevail.size() << "\n";
  for( const auto & [ w , d ] : op.f_prevail )
   output << w << " " << d << "\n";
  output << op.f_effect.size() << "\n";
  for( const auto & e : op.f_effect ) {
   output << e.f_cond.size();
   for( const auto & [ w , d ] : e.f_cond )
    output << " " << w << " " << d;
   output << " " << e.f_var << " " << e.f_pre << " " << e.f_post << "\n";
   }
  output << cost[ o ] << "\nend_operator\n";
  }
 // the rules, the default of a derived variable being its initial value
 output << v_Axioms.size() << "\n";
 for( const auto & ax : v_Axioms ) {
  output << "begin_rule\n" << ax.f_body.size() << "\n";
  for( const auto & [ w , d ] : ax.f_body )
   output << w << " " << d << "\n";
  output << ax.f_var << " " << v_Init[ ax.f_var ] << " " << ax.f_value
	 << "\nend_rule\n";
  }

 }  // end( PlanningBlock::write_sas )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::clear_structure( void )
{
 // the Function of the rows and of the Objective are emptied before the
 // sub-Block, whose Variable they use, are deleted, since a row of a leaf
 // of kStar uses Variable of other sub-Block
 for( auto rows : v_rows )
  Constraint::clear( *rows );
 f_Yobj.clear();
 f_robj.clear();
 f_cobj.clear();
 if( f_PFB )  // its PolyhedralFunction uses the flows of the MCFBlock
  f_PFB->get_PolyhedralFunction().clear();
 for( auto & obj : v_lobj )
  obj.clear();
 for( auto & r : v_lmrow )
  r.clear();
 for( auto & r : v_trow )
  r.clear();
 for( auto & r : v_prow )
  r.clear();
 reset_static_constraints();
 reset_static_variables();
 reset_objective();

 reset_nested_Block();  // the AbstractBlock delete their sub-Block
 f_YB = nullptr;
 f_center = nullptr;
 f_Yobj.set_function( nullptr , eNoMod );
 f_robj.set_function( nullptr , eNoMod );
 f_cobj.set_function( nullptr , eNoMod );

 // what the AbstractBlock were given, which they do not delete
 v_xstore.clear();
 v_rstore.clear();
 v_ubstore.clear();
 v_lobj.clear();
 v_Y = nullptr;
 v_Z = nullptr;
 f_PFB = nullptr;
 f_inner = nullptr;
 v_scrow = nullptr;
 v_src.clear();
 v_UB = nullptr;
 v_DRow = nullptr;
 v_step = nullptr;
 v_yvis = nullptr;
 v_vvar.clear();
 v_vdesc.clear();
 v_vbigm.clear();
 v_vrow = nullptr;

 v_link.clear();
 v_prevail.clear();
 v_rstep.clear();
 v_rcopy.clear();
 v_rows.clear();
 v_lmrow.clear();
 v_lmset.clear();
 m_lmidx.clear();
 v_lmptr.clear();
 v_lmon.clear();
 v_lmact.clear();
 v_trow.clear();
 v_tcut.clear();
 v_tptr.clear();
 s_tcut.clear();
 v_prow.clear();
 v_pcut.clear();
 v_pptr.clear();
 v_rx.clear();
 v_fvars.clear();
 v_radix.clear();
 v_vfact.clear();
 v_class.clear();
 v_nnodes.clear();
 v_flow.clear();
 v_x.clear();
 v_xpos.clear();
 v_arcs.clear();
 v_le.clear();
 v_labof.clear();
 v_lab.clear();
 v_step_arcs.clear();
 v_keep.clear();
 v_sink.clear();
 v_center.clear();
 v_leafblk.clear();
 v_owner.clear();
 v_copy.clear();
 m_copy.clear();
 f_nmaster = 0;
 AR = 0;

 }  // end( PlanningBlock::clear_structure )

/*--------------------------------------------------------------------------*/

void PlanningBlock::guts_of_destructor( void )
{
 clear_structure();
 f_structure = kNoStructure;
 f_horizon = 0;
 f_bound = 0;
 v_groups_set.clear();
 v_DCost.clear();
 v_Budget.clear();
 f_future = false;
 f_scopy = false;
 f_source = false;
 f_gpen = 0;
 f_sys = 0;
 f_lcomb = false;
 v_center_set.clear();
 f_lmrows = false;
 f_visits = false;
 f_cover = false;
 f_h2 = false;
 f_pruned = false;
 v_orig.clear();
 v_pruned.clear();
 f_h2mutex = f_h2unr = 0;
 f_h2dis = f_bisim = f_pairs = false;
 f_peps = 1e-6;
 f_h2mx.reset();
 delete f_lmcut;
 f_lmcut = nullptr;
 f_tpair = false;
 v_tpair.clear();
 m_tpair.clear();
 v_veff.clear();

 }  // end( PlanningBlock::guts_of_destructor )

/*--------------------------------------------------------------------------*/

void PlanningBlock::rebuild_if( int st , const std::string & prfx )
{
 if( f_structure != st )
  return;
 if( AR & HasVar )
  throw( std::logic_error( prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );
 clear_structure();  // built again by the caller

 }  // end( PlanningBlock::rebuild_if )

/*--------------------------------------------------------------------------*/

void PlanningBlock::check_data( const std::string & prfx ) const
{
 const Index nv = get_NVars();
 for( auto d : v_Domain )
  if( d == 0 )
   throw( std::invalid_argument( prfx + "empty domain" ) );
 if( v_Init.size() != nv )
  throw( std::invalid_argument( prfx + "the initial state does not have "
				"one value per variable" ) );
 const auto fact = [ & ]( Index v , Index d , const char * what ) {
  if( ( v >= nv ) || ( d >= v_Domain[ v ] ) )
   throw( std::invalid_argument( prfx + "wrong fact in " + what ) );
  };
 for( Index v = 0 ; v < nv ; ++v )
  fact( v , v_Init[ v ] , "the initial state" );
 for( const auto & [ v , d ] : v_Goal )
  fact( v , d , "the goal" );
 for( const auto & op : v_Ops ) {
  if( ( ! ( op.f_cost >= 0 ) ) || ( op.f_cost == Inf< double >() ) )
   throw( std::invalid_argument( prfx + "wrong cost of " + op.f_name ) );
  for( const auto & [ w , d ] : op.f_prevail )
   fact( w , d , "a prevail condition" );
  for( const auto & e : op.f_effect ) {
   fact( e.f_var , e.f_post , "an effect" );
   if( e.f_pre >= 0 )
    fact( e.f_var , Index( e.f_pre ) , "an effect" );
   for( const auto & [ w , d ] : e.f_cond )
    fact( w , d , "a condition of an effect" );
   }
  // a prevail condition on a variable that a conditional effect may change
  // would not hold after the operator, and no structure knows that
  for( const auto & [ w , d ] : op.f_prevail )
   for( const auto & e : op.f_effect )
    if( ( ! e.f_cond.empty() ) && ( e.f_var == w ) )
     throw( std::invalid_argument( prfx + op.f_name + " has a prevail "
				   "condition on a variable of a "
				   "conditional effect" ) );
  // two unconditional effects on a variable must give it the same value
  for( auto e1 = op.f_effect.begin() ; e1 != op.f_effect.end() ; ++e1 )
   if( e1->f_cond.empty() )
    for( auto e2 = std::next( e1 ) ; e2 != op.f_effect.end() ; ++e2 )
     if( e2->f_cond.empty() && ( e2->f_var == e1->f_var ) &&
	 ( e2->f_post != e1->f_post ) )
      throw( std::invalid_argument( prfx + op.f_name + " gives two values "
				    "to a variable" ) );
  // the derived variables are not changed by the operators
  for( const auto & e : op.f_effect )
   if( is_derived( e.f_var ) )
    throw( std::invalid_argument( prfx + op.f_name + " has an effect on a "
				  "derived variable" ) );
  }

 // the axioms: the head on a derived variable, giving a value other than
 // its default, the same one for all the rules of the variable, and the
 // body on the primary variables, on the derived ones of lower layers and
 // on those of the same layer at a value other than their default
 if( ( ! v_Layer.empty() ) && ( v_Layer.size() != nv ) )
  throw( std::invalid_argument( prfx + "the layers are not one per "
				"variable" ) );
 for( auto l : v_Layer )
  if( l < -1 )
   throw( std::invalid_argument( prfx + "wrong axiom layer" ) );
 std::vector< int > given( nv , -1 );
 for( const auto & ax : v_Axioms ) {
  fact( ax.f_var , ax.f_value , "the head of an axiom" );
  const int l = get_layer( ax.f_var );
  if( l < 0 )
   throw( std::invalid_argument( prfx + "the head of an axiom is not a "
				 "derived variable" ) );
  if( ax.f_value == v_Init[ ax.f_var ] )
   throw( std::invalid_argument( prfx + "an axiom gives its default" ) );
  if( ( given[ ax.f_var ] >= 0 ) &&
      ( Index( given[ ax.f_var ] ) != ax.f_value ) )
   throw( std::invalid_argument( prfx + "two axioms give two values to "
				 "variable " + std::to_string( ax.f_var ) ) );
  given[ ax.f_var ] = int( ax.f_value );
  for( const auto & [ w , d ] : ax.f_body ) {
   fact( w , d , "the body of an axiom" );
   const int lw = get_layer( w );
   if( ( lw > l ) || ( ( lw == l ) && ( d == v_Init[ w ] ) ) )
    throw( std::invalid_argument( prfx + "the body of an axiom asks a "
				  "derived variable of a higher layer, or "
				  "of its own at the default" ) );
   }
  }
 }  // end( PlanningBlock::check_data )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_axioms( std::vector< int > && Layer ,
				std::vector< Axiom > && Ax )
{
 if( std::none_of( Layer.begin() , Layer.end() ,
		   []( int l ) { return( l >= 0 ); } ) )
  Layer.clear();
 v_Layer = std::move( Layer );
 v_Axioms = std::move( Ax );

 // the axioms by the layer of their head, in the order of the file within
 // a layer (the indices are checked by check_data())
 const auto lay = [ & ]( Index a ) {
  const Index w = v_Axioms[ a ].f_var;
  return( w < v_Layer.size() ? v_Layer[ w ] : -1 );
  };
 v_axord.resize( v_Axioms.size() );
 std::iota( v_axord.begin() , v_axord.end() , Index( 0 ) );
 std::stable_sort( v_axord.begin() , v_axord.end() ,
		   [ & ]( Index a , Index b ) { return( lay( a ) <
							lay( b ) ); } );
 v_laybeg.clear();
 for( Index k = 0 ; k < v_axord.size() ; ++k )
  if( ( k == 0 ) || ( lay( v_axord[ k ] ) != lay( v_axord[ k - 1 ] ) ) )
   v_laybeg.push_back( k );
 v_laybeg.push_back( v_axord.size() );

 }  // end( PlanningBlock::set_axioms )

/*--------------------------------------------------------------------------*/

void PlanningBlock::eval_axioms( std::vector< Index > & s ) const
{
 // all the derived variables at their default, then each layer to its
 // fixed point; with the bodies on the layers below, or on the same one at
 // values other than the default, which are never undone, the fixed point
 // does not depend on the order of the rules
 for( Index v = 0 ; v < v_Layer.size() ; ++v )
  if( v_Layer[ v ] >= 0 )
   s[ v ] = v_Init[ v ];
 for( Index k = 0 ; k + 1 < v_laybeg.size() ; ++k )
  for( bool changed = true ; changed ; ) {
   changed = false;
   for( Index i = v_laybeg[ k ] ; i < v_laybeg[ k + 1 ] ; ++i ) {
    const auto & ax = v_Axioms[ v_axord[ i ] ];
    if( s[ ax.f_var ] == ax.f_value )
     continue;
    if( std::all_of( ax.f_body.begin() , ax.f_body.end() ,
		     [ & ]( const Prevail & b ) {
		      return( s[ b.first ] == b.second ); } ) ) {
     s[ ax.f_var ] = ax.f_value;
     changed = true;
     }
    }
   }
 }  // end( PlanningBlock::eval_axioms )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::asks_derived( void ) const
{
 if( v_Layer.empty() )
  return( false );
 for( const auto & [ v , d ] : v_Goal )
  if( is_derived( v ) )
   return( true );
 for( const auto & op : v_Ops ) {
  for( const auto & [ w , d ] : op.f_prevail )
   if( is_derived( w ) )
    return( true );
  for( const auto & e : op.f_effect )
   for( const auto & [ w , d ] : e.f_cond )
    if( is_derived( w ) )
     return( true );
  }
 return( false );

 }  // end( PlanningBlock::asks_derived )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< Block::Index > > PlanningBlock::primary_groups(
		     std::vector< std::vector< Index > > && groups ) const
{
 if( v_Layer.empty() )
  return( std::move( groups ) );
 std::vector< std::vector< Index > > out;
 for( auto & g : groups ) {
  g.erase( std::remove_if( g.begin() , g.end() ,
			   [ & ]( Index v ) { return( is_derived( v ) ); } ) ,
	   g.end() );
  if( ! g.empty() )
   out.push_back( std::move( g ) );
  }
 return( out );

 }  // end( PlanningBlock::primary_groups )

/*--------------------------------------------------------------------------*/

double PlanningBlock::num_states( void ) const
{
 double n = 1;
 for( auto d : v_Domain )
  n *= d;
 return( std::isfinite( n ) ? n : Inf< double >() );

 }  // end( PlanningBlock::num_states )

/*--------------------------------------------------------------------------*/

double PlanningBlock::count_bound( Index o ) const
{
 // with a soft goal, the empty plan costs at most the penalty of every
 // factor, and so does an optimal plan; with no bound on the cost, or for
 // an operator of zero cost, none: the number of states would be a valid
 // one, but its size spoils the numerics of the Solver of the sub-Blocks
 const double C = f_bound > 0 ? f_bound
                              : f_gpen * double( v_fvars.empty() ? get_NVars()
						        : v_fvars.size() );
 const double c = v_Ops[ o ].f_cost;
 const double U = ( C > 0 ) && ( c > 0 ) ? std::floor( C / c + 1e-9 )
                                         : Inf< double >();
 return( std::min( U , get_operator_budget( o ) ) );

 }  // end( PlanningBlock::count_bound )

/*--------------------------------------------------------------------------*/

double PlanningBlock::design_bound( Index o ) const
{
 // the big-M of the design row of o needs to be finite, and the number of
 // states, a bound since an optimal plan need not visit a state twice, is
 // the one there is when the cost gives none
 const double U = count_bound( o );
 return( U < Inf< double >() ? U : num_states() );

 }  // end( PlanningBlock::design_bound )

/*--------------------------------------------------------------------------*/

int PlanningBlock::goal_of( Index v ) const
{
 for( const auto & [ w , d ] : v_Goal )
  if( w == v )
   return( int( d ) );
 return( -1 );

 }  // end( PlanningBlock::goal_of )

/*--------------------------------------------------------------------------*/

Block::Index PlanningBlock::node_of( Index i ,
				     const std::vector< Index > & s ) const
{
 // a derived variable is read at its default, where its flow stays
 Index n = 0;
 for( Index k = 0 ; k < v_fvars[ i ].size() ; ++k ) {
  const Index v = v_fvars[ i ][ k ];
  n += ( is_derived( v ) ? v_Init[ v ] : s[ v ] ) * v_radix[ i ][ k ];
  }
 if( ( i < v_class.size() ) && ( ! v_class[ i ].empty() ) )
  return( v_class[ i ][ n ] );  // the class, in a shrunk graph
 return( n );

 }  // end( PlanningBlock::node_of )

/*--------------------------------------------------------------------------*/

Block::Index PlanningBlock::factor_size( Index i ) const
{
 Index n = 1;
 for( auto v : v_fvars[ i ] )
  n *= v_Domain[ v ];
 return( n );

 }  // end( PlanningBlock::factor_size )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::in_factor( Index i , Index v ) const
{
 return( std::find( v_fvars[ i ].begin() , v_fvars[ i ].end() , v ) !=
	 v_fvars[ i ].end() );
 }

/*--------------------------------------------------------------------------*/

bool PlanningBlock::agrees_with_goal( Index i , Index n ) const
{
 for( Index k = 0 ; k < v_fvars[ i ].size() ; ++k ) {
  const Index v = v_fvars[ i ][ k ];
  const int g = is_derived( v ) ? -1 : goal_of( v );  // derived: dropped
  if( ( g >= 0 ) &&
      ( ( n / v_radix[ i ][ k ] ) % v_Domain[ v ] != Index( g ) ) )
   return( false );
  }
 return( true );

 }  // end( PlanningBlock::agrees_with_goal )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::changes_leaves_only( Index o ) const
{
 bool any = false;
 for( const auto & e : v_Ops[ o ].f_effect )
  if( e.f_pre != int( e.f_post ) ) {
   if( v_leafblk[ e.f_var ] == Inf< Index >() )
    return( false );
   any = true;
   }
 return( any );

 }  // end( PlanningBlock::changes_leaves_only )

/*--------------------------------------------------------------------------*/

Block::Index PlanningBlock::copy_index( Index w , Index d , Index t ) const
{
 return( f_nmaster * f_horizon + m_copy.at( { w , d } ) * f_horizon + t );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::check_ops( const Subset & ops ,
			       const std::string & prfx ) const
{
 for( auto o : ops )
  if( o >= get_NOps() )
   throw( std::invalid_argument( prfx + "operator " + std::to_string( o ) +
				 " does not exist" ) );

 }  // end( PlanningBlock::check_ops )

/*--------------------------------------------------------------------------*/

void PlanningBlock::issue_mod( int type , Subset && chg , const Range * rng ,
			       ModParam issueMod )
{
 if( ! issue_pmod( issueMod , PlanningBlockMod::changes_of( type ) ) )
  return;
 if( rng )
  add_Modification( std::make_shared< PlanningBlockRngdMod >( this , type ,
							      *rng ) ,
		    Observer::par2chnl( issueMod ) );
 else {
  std::sort( chg.begin() , chg.end() );
  add_Modification( std::make_shared< PlanningBlockSbstMod >( this , type ,
							std::move( chg ) ) ,
		    Observer::par2chnl( issueMod ) );
  }
 }  // end( PlanningBlock::issue_mod )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_init( MF_int_sp NInit , Subset && nms ,
			      const Range * rng ,
			      ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_init( NInit , Subset( nms ) , rng , issueMod , issueAMod );
 static const std::string _prfx = "PlanningBlock::chg_init: ";

 if( NInit.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"variables" ) );

 // the variables whose initial value changes, with the new one
 Subset chg;
 std::vector< Index > val;
 for( Index i = 0 ; i < nms.size() ; ++i ) {
  const auto v = nms[ i ];
  if( ( v >= get_NVars() ) || ( NInit[ i ] < 0 ) ||
      ( Index( NInit[ i ] ) >= v_Domain[ v ] ) )
   throw( std::invalid_argument( _prfx + "wrong value of variable " +
				 std::to_string( v ) ) );
  if( v_Init[ v ] != Index( NInit[ i ] ) ) {
   if( is_derived( v ) )
    throw( std::invalid_argument( _prfx + "variable " + std::to_string( v )
				  + " is derived" ) );
   chg.push_back( v );
   val.push_back( Index( NInit[ i ] ) );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( ! not_dry_run( issueMod ) ) {
  issue_mod( PlanningBlockMod::eChgInit , std::move( chg ) , rng , issueMod );
  return;
  }

 // the factors of the changed variables, each once, and the node of the
 // old initial state in each of them
 Subset fct;
 if( ( ! f_source ) && ( v_vfact.size() == get_NVars() ) )
  for( auto v : chg )
   fct.insert( fct.end() , v_vfact[ v ].begin() , v_vfact[ v ].end() );
 std::sort( fct.begin() , fct.end() );
 fct.erase( std::unique( fct.begin() , fct.end() ) , fct.end() );
 std::vector< Index > old( fct.size() );
 for( Index k = 0 ; k < fct.size() ; ++k )
  old[ k ] = node_of( fct[ k ] , v_Init );

 for( Index k = 0 ; k < chg.size() ; ++k )
  v_Init[ chg[ k ] ] = val[ k ];

 // the whole change in one channel per representation: the abstract one
 // holds only new sides of rows, the physical one the MCFBlockMod and the
 // PlanningBlockMod
 const auto iAM = open_if_needed( issueAMod , 2 );
 const Index npm = issue_pmod( issueMod ) ? fct.size() + 1 : 0;
 const auto iPM = open_if_needed( issueMod , npm );

 // in the graph of each factor, the unit of supply moves from the node of
 // the old initial state to that of the new one (at step 0), unless the
 // two are one class of a graph shrunk by bisimulation
 static const std::vector< double > dfct = { 0 , -1 };
 for( Index k = 0 ; k < fct.size() ; ++k )
  if( const Index nw = node_of( fct[ k ] , v_Init ) ; nw != old[ k ] )
   v_flow[ fct[ k ] ]->chg_dfcts( dfct , Subset{ old[ k ] , nw } , false ,
				  iPM , iAM );

 update_landmark_rows( iAM );
 update_transport_rows( iAM );
 update_pair_rows( iAM );
 update_visit_rows( iAM );
 close_if_needed( iAM , 2 );

 issue_mod( PlanningBlockMod::eChgInit , std::move( chg ) , rng , iPM );
 close_if_needed( iPM , npm );

 }  // end( PlanningBlock::set_init )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_goal( MF_int_sp NGoal , Subset && nms ,
			      const Range * rng ,
			      ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_goal( NGoal , Subset( nms ) , rng , issueMod , issueAMod );
 static const std::string _prfx = "PlanningBlock::chg_goal: ";

 if( NGoal.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"variables" ) );

 // the variables whose goal value changes, with the new one
 Subset chg;
 std::vector< int > val;
 for( Index i = 0 ; i < nms.size() ; ++i ) {
  const auto v = nms[ i ];
  if( ( v >= get_NVars() ) || ( NGoal[ i ] < -1 ) ||
      ( NGoal[ i ] >= int( v_Domain[ v ] ) ) )
   throw( std::invalid_argument( _prfx + "wrong value of variable " +
				 std::to_string( v ) ) );
  if( goal_of( v ) != NGoal[ i ] ) {
   if( is_timed() && is_derived( v ) && ( NGoal[ i ] >= 0 ) )
    throw( std::invalid_argument( _prfx + "kTimeExpanded and kStar do not "
				  "read derived variables" ) );
   chg.push_back( v );
   val.push_back( NGoal[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 // the graphs disambiguated or shrunk hold for the goal they are built on
 if( ( f_h2dis || f_bisim ) && ( ! v_flow.empty() ) )
  throw( std::logic_error( _prfx + "the graphs disambiguated by h^2 or "
			   "shrunk by bisimulation hold for their goal" ) );

 if( not_dry_run( issueMod ) ) {
  for( Index k = 0 ; k < chg.size() ; ++k ) {
   const auto v = chg[ k ];
   const int g = val[ k ];
   const auto it = std::find_if( v_Goal.begin() , v_Goal.end() ,
				 [ v ]( const auto & p ) {
				  return( p.first == v ); } );
   if( g < 0 )
    v_Goal.erase( it );
   else
    if( it == v_Goal.end() )
     v_Goal.emplace_back( v , Index( g ) );
    else
     it->second = Index( g );
   }

  // in the graph of each factor of a changed variable, the arcs into the
  // sink from the nodes that agree with the goal are open, the others closed,
  // or with a soft goal they cost 0 and the penalty
  for( Index i = 0 ; i < v_flow.size() ; ++i )
   if( std::any_of( chg.begin() , chg.end() , [ & ]( Index v ) {
	             return( in_factor( i , v ) ); } ) ) {
    if( f_gpen > 0 ) {
     Subset arcs( factor_size( i ) );
     std::vector< double > cst( factor_size( i ) );
     for( Index n = 0 ; n < factor_size( i ) ; ++n ) {
      arcs[ n ] = v_sink[ i ] + n;
      cst[ n ] = goal_cost( i , n );
      }
     v_flow[ i ]->chg_costs( cst , std::move( arcs ) , true , issueMod ,
			     issueAMod );
     continue;
     }
    Subset opn , cls;
    for( Index n = 0 ; n < factor_size( i ) ; ++n )
     ( agrees_with_goal( i , n ) ? opn : cls ).push_back( v_sink[ i ] + n );
    if( ! cls.empty() )
     v_flow[ i ]->close_arcs( std::move( cls ) , true , issueMod ,
			      issueAMod );
    v_flow[ i ]->open_arcs( std::move( opn ) , true , issueMod , issueAMod );
    }

  // the distances of the pair rows, with the new arcs into the sinks
  for( Index k = 0 ; k < v_pcut.size() ; ++k ) {
   pair_distances( v_pcut[ k ] );
   if( const double r = pair_lhs( v_pcut[ k ] ) ;
       r != v_pptr[ k ]->get_lhs() )
    v_pptr[ k ]->set_lhs( r , un_ModBlock( issueAMod ) );
   }
  }

 if( not_dry_run( issueMod ) )
  update_landmark_rows( issueAMod );

 issue_mod( PlanningBlockMod::eChgGoal , std::move( chg ) , rng , issueMod );

 }  // end( PlanningBlock::set_goal )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_costs( MF_dbl_sp NCost , Subset && nms ,
			       const Range * rng ,
			       ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_costs( NCost , Subset( nms ) , rng , issueMod , issueAMod );
 static const std::string _prfx = "PlanningBlock::chg_costs: ";

 if( NCost.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"operators" ) );
 check_ops( nms , _prfx );

 // the operators whose cost changes, with the new one
 Subset chg;
 std::vector< double > cst;
 for( Index i = 0 ; i < nms.size() ; ++i ) {
  if( ( ! ( NCost[ i ] >= 0 ) ) || ( NCost[ i ] == Inf< double >() ) )
   throw( std::invalid_argument( _prfx + "wrong cost of operator " +
				 std::to_string( nms[ i ] ) ) );
  if( v_Ops[ nms[ i ] ].f_cost != NCost[ i ] ) {
   chg.push_back( nms[ i ] );
   cst.push_back( NCost[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) ) {
  for( Index i = 0 ; i < chg.size() ; ++i )
   v_Ops[ chg[ i ] ].f_cost = cst[ i ];

  if( ! v_x.empty() ) {
   // the coefficients of the Objective that holds the x of each operator,
   // that of x_{o,t} being the ( f_pos + t * f_stride )-th
   const Index T = is_timed() ? f_horizon : 1;
   std::map< FRealObjective * ,
	     std::pair< Subset , LinearFunction::Vec_FunctionValue > > cf;
   for( Index i = 0 ; i < chg.size() ; ++i ) {
    const auto & p = v_xpos[ chg[ i ] ];
    auto & [ idx , coef ] = cf[ p.f_obj ];
    for( Index t = 0 ; t < T ; ++t ) {
     idx.push_back( p.f_pos + t * p.f_stride );
     coef.push_back( cst[ i ] );
     }
    }
   for( auto & [ obj , ic ] : cf ) {
    auto lf = static_cast< LinearFunction * >( obj->get_function() );
    lf->modify_coefficients( std::move( ic.second ) , std::move( ic.first ) ,
			     false , un_ModBlock( issueAMod ) );
    }

   // with a bound on the optimal cost, U_o depends on c( o )
   if( ( f_bound > 0 ) || ( f_gpen > 0 ) )
    update_bounds( chg , issueMod , issueAMod );
   }
  }

 if( not_dry_run( issueMod ) )
  update_landmark_rows( issueAMod );

 issue_mod( PlanningBlockMod::eChgCost , std::move( chg ) , rng , issueMod );

 }  // end( PlanningBlock::set_costs )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_budgets( MF_dbl_sp NBudget , Subset && nms ,
				 const Range * rng ,
				 ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_budgets( NBudget , Subset( nms ) , rng , issueMod ,
			issueAMod );
 static const std::string _prfx = "PlanningBlock::chg_operator_budgets: ";

 if( NBudget.size() < nms.size() )
  throw( std::invalid_argument( _prfx + "the span is shorter than the "
				"operators" ) );
 check_ops( nms , _prfx );

 // the operators whose budget changes, with the new one
 Subset chg;
 std::vector< double > bdg;
 for( Index i = 0 ; i < nms.size() ; ++i ) {
  const double b = NBudget[ i ];
  if( ( ! ( b >= 0 ) ) ||
      ( ( b < Inf< double >() ) && ( b != std::floor( b ) ) ) )
   throw( std::invalid_argument( _prfx + "wrong budget of operator " +
				 std::to_string( nms[ i ] ) ) );
  if( get_operator_budget( nms[ i ] ) != b ) {
   chg.push_back( nms[ i ] );
   bdg.push_back( b );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;
 if( is_timed() && std::any_of( bdg.begin() , bdg.end() , []( double b ) {
				 return( b < Inf< double >() ); } ) )
  throw( std::logic_error( _prfx + "a structure over a horizon has no "
			   "budgets" ) );

 if( not_dry_run( issueMod ) ) {
  if( v_Budget.empty() )
   v_Budget.assign( get_NOps() , Inf< double >() );
  for( Index i = 0 ; i < chg.size() ; ++i )
   v_Budget[ chg[ i ] ] = bdg[ i ];
  update_bounds( chg , issueMod , issueAMod );
  }

 issue_mod( PlanningBlockMod::eChgBudget , std::move( chg ) , rng ,
	    issueMod );

 }  // end( PlanningBlock::set_budgets )

/*--------------------------------------------------------------------------*/

void PlanningBlock::update_bounds( c_Subset & ops , ModParam issueMod ,
				   ModParam issueAMod )
{
 if( ! v_UB )  // no structure, or one over a horizon
  return;

 // U_o is the bound on Y_o, the big-M of its design and visit rows and,
 // summed over the label, the capacity of the arcs of o
 for( auto o : ops ) {
  const double U = count_bound( o );
  ( *v_UB )[ o ].set_rhs( U , un_ModBlock( issueAMod ) );
  if( v_DRow ) {
   auto lf = static_cast< LinearFunction * >(
			      ( *v_DRow )[ o ].get_function() );
   lf->modify_coefficient( 1 , -design_bound( o ) ,
			   un_ModBlock( issueAMod ) );
   }
  if( v_vrow )
   for( auto k : v_vbigm[ o ] ) {
    auto & row = ( *v_vrow )[ k ];
    auto lf = static_cast< LinearFunction * >( row.get_function() );
    lf->modify_coefficient( 1 , U < Inf< double >() ? -U : 0 ,
			    un_ModBlock( issueAMod ) );
    row.set_rhs( visit_rhs( v_vdesc[ k ] ) , un_ModBlock( issueAMod ) );
    }
  for( Index k = 0 ; k < v_arcs[ o ].size() ; ++k ) {
   const auto & [ i , arcs ] = v_arcs[ o ][ k ];
   double Ul = 0;  // the capacity of the arcs of the label of o
   for( auto o2 : v_lab[ i ][ v_labof[ o ][ k ] ] )
    Ul += count_bound( o2 );
   const std::vector< double > cap( arcs.size() , Ul );
   v_flow[ i ]->chg_ucaps( cap , Subset( arcs ) , true , issueMod ,
			   issueAMod );
   }
  }
 }  // end( PlanningBlock::update_bounds )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_available( Subset && ops , bool avail ,
				   const Range * rng ,
				   ModParam issueMod , ModParam issueAMod )
{
 if( f_inner )  // the PlanningBlock of the stage changes as well
  f_inner->set_available( Subset( ops ) , avail , rng , issueMod ,
			  issueAMod );
 check_ops( ops , avail ? "PlanningBlock::open_ops: "
	                : "PlanningBlock::close_ops: " );

 // the operators that change
 Subset chg;
 for( auto o : ops )
  if( v_Avail[ o ] != avail )
   chg.push_back( o );
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) ) {
  const Index no = get_NOps();
  const bool timed = is_timed();
  const Index T = timed ? f_horizon : 1;
  for( auto o : chg ) {
   v_Avail[ o ] = avail;
   if( v_x.empty() )  // no sub-Block, the data alone
    continue;

   // the Variable of o fixed to 0, or free again
   for( Index t = 0 ; t < T ; ++t ) {
    auto x = v_x[ o + t * no ];
    if( ! avail )
     x->set_value( 0 );
    x->is_fixed( ! avail , un_ModBlock( issueAMod ) );
    }

   // the arcs of o, at every step over a horizon, closed or opened; with no
   // time index they are those of its label, closed when all of its
   // operators are
   for( Index k = 0 ; k < v_arcs[ o ].size() ; ++k ) {
    const auto & [ i , arcs ] = v_arcs[ o ][ k ];
    if( ( ! avail ) && ( ! timed ) ) {
     const auto & lab = v_lab[ i ][ v_labof[ o ][ k ] ];
     if( std::any_of( lab.begin() , lab.end() ,
		      [ & ]( Index o2 ) { return( v_Avail[ o2 ] ); } ) )
      continue;
     }
    const Index sa = timed ? v_step_arcs[ i ] : 0;
    Subset a;
    a.reserve( arcs.size() * T );
    for( Index t = 0 ; t < T ; ++t )
     for( auto k : arcs )
      a.push_back( k + t * sa );
    if( avail )
     v_flow[ i ]->open_arcs( std::move( a ) , true , issueMod , issueAMod );
    else
     v_flow[ i ]->close_arcs( std::move( a ) , true , issueMod , issueAMod );
    }
   }
  }

 if( not_dry_run( issueMod ) )
  update_landmark_rows( issueAMod );

 issue_mod( avail ? PlanningBlockMod::eOpenOps : PlanningBlockMod::eCloseOps ,
	    std::move( chg ) , rng , issueMod );

 }  // end( PlanningBlock::set_available )

/*--------------------------------------------------------------------------*/

std::vector< std::pair< Block::Index , Block::Index > >
PlanningBlock::interactions( void ) const
{
 // { v , w } if some operator changes v and mentions w (in a prevail
 // condition, an effect or a condition of an effect), or vice versa, w
 // being primary
 std::set< std::pair< Index , Index > > pairs;
 for( const auto & op : v_Ops ) {
  std::vector< Index > chg , all;
  for( const auto & [ w , d ] : op.f_prevail )
   if( ! is_derived( w ) )
    all.push_back( w );
  for( const auto & e : op.f_effect ) {
   all.push_back( e.f_var );
   if( e.f_pre != int( e.f_post ) )
    chg.push_back( e.f_var );
   for( const auto & [ w , d ] : e.f_cond )
    if( ! is_derived( w ) )
     all.push_back( w );
   }
  for( auto v : chg )
   for( auto w : all )
    if( v != w )
     pairs.insert( std::minmax( v , w ) );
  }
 return( std::vector< std::pair< Index , Index > >( pairs.begin() ,
						      pairs.end() ) );

 }  // end( PlanningBlock::interactions )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< Block::Index > >
PlanningBlock::default_groups( void ) const
{
 // the systematic groups, if asked for and if there are any
 if( f_sys > 0 )
  if( auto sg = systematic_groups( f_sys ) ; ! sg.empty() ) {
   // with the cover, a group of one variable for each variable in none
   if( f_cover ) {
    std::vector< bool > in( get_NVars() , false );
    for( const auto & g : sg )
     for( auto v : g )
      in[ v ] = true;
    for( Index v = 0 ; v < get_NVars() ; ++v )
     if( ! in[ v ] )
      sg.push_back( { v } );
    }
   return( sg );
   }

 // the pairs of interacting variables, and the others alone
 std::vector< std::vector< Index > > groups;
 std::vector< bool > covered( get_NVars() , false );
 for( const auto & [ v , w ] : interactions() ) {
  groups.push_back( { v , w } );
  covered[ v ] = covered[ w ] = true;
  }
 for( Index v = 0 ; v < get_NVars() ; ++v )
  if( ( ! covered[ v ] ) && ( ! is_derived( v ) ) )
   groups.push_back( { v } );
 return( groups );

 }  // end( PlanningBlock::default_groups )

/*--------------------------------------------------------------------------*/

std::vector< Block::Index > PlanningBlock::default_center( void ) const
{
 // a vertex cover of the interactions, taking each time the variable that
 // covers the most of those left, so that no operator mentions two leaves
 const auto edges = interactions();
 std::vector< bool > left( edges.size() , true ) , in( get_NVars() , false );
 for( ;; ) {
  std::vector< Index > deg( get_NVars() , 0 );
  for( Index e = 0 ; e < edges.size() ; ++e )
   if( left[ e ] ) {
    ++deg[ edges[ e ].first ];
    ++deg[ edges[ e ].second ];
    }
  const auto best = std::max_element( deg.begin() , deg.end() );
  if( ( best == deg.end() ) || ( *best == 0 ) )
   break;
  const Index v = Index( best - deg.begin() );
  in[ v ] = true;
  for( Index e = 0 ; e < edges.size() ; ++e )
   if( ( edges[ e ].first == v ) || ( edges[ e ].second == v ) )
    left[ e ] = false;
  }

 std::vector< Index > center;
 for( Index v = 0 ; v < get_NVars() ; ++v )
  if( in[ v ] )
   center.push_back( v );
 return( center );

 }  // end( PlanningBlock::default_center )

/*--------------------------------------------------------------------------*/

void PlanningBlock::build_structure( void )
{
 static const std::string _prfx = "PlanningBlock::build_structure: ";

 const Index nv = get_NVars();
 const Index no = get_NOps();
 const bool timed = is_timed();
 const Index T = timed ? f_horizon : 1;

 // the budgets are of the structures with no time index
 if( timed && std::any_of( v_Budget.begin() , v_Budget.end() ,
			   []( double b ) { return( b < Inf< double >() ); }
			   ) )
  throw( std::invalid_argument( _prfx + "a structure over a horizon has no "
				"budgets" ) );

 // what the structures over a horizon and kStar do not have, checked
 // before anything is built
 if( timed && f_condeff )
  throw( std::invalid_argument( _prfx + "kTimeExpanded and kStar have no "
				"conditional effects" ) );
 if( timed && asks_derived() )
  throw( std::invalid_argument( _prfx + "kTimeExpanded and kStar do not "
				"read derived variables" ) );
 if( f_structure == kStar ) {
  if( ! v_DCost.empty() )
   throw( std::invalid_argument( _prfx + "kStar has no design Variable" ) );
  if( f_future )
   throw( std::invalid_argument( _prfx + "kStar has no future cost" ) );
  }

 // the copy of the state: the only sub-Block is the PlanningBlock of the
 // stage, whose state comes from a source, the rows of the copy being
 // generated with the abstract constraints
 if( f_scopy ) {
  if( ( f_structure != kTimeExpanded ) || ( ! f_future ) )
   throw( std::invalid_argument( _prfx + "the copy of the state needs "
				 "kTimeExpanded with the future cost" ) );
  f_inner = new PlanningBlock( this );
  auto ops = v_Ops;
  f_inner->load( std::vector< Index >( v_Domain ) ,
		 std::vector< Index >( v_Init ) ,
		 std::vector< Prevail >( v_Goal ) , std::move( ops ) ,
		 std::vector< int >( v_Layer ) ,
		 std::vector< Axiom >( v_Axioms ) );
  f_inner->v_Avail = v_Avail;
  f_inner->v_DCost = v_DCost;
  f_inner->v_Budget = v_Budget;
  f_inner->f_future = true;
  f_inner->f_source = true;
  f_inner->f_gpen = f_gpen;
  f_inner->f_structure = f_structure;
  f_inner->f_horizon = f_horizon;
  f_inner->build_structure();
  add_nested_Block( f_inner );
  f_robj.set_function( new LinearFunction() , eNoMod );
  f_robj.set_sense( Objective::eMin , eNoMod );
  set_objective( & f_robj , eNoMod );
  return;
  }

 // the factors: the groups with kGroups, single variables otherwise
 v_fvars.clear();
 if( f_structure == kGroups )
  v_fvars = primary_groups( v_groups_set.empty() ? default_groups()
			                          : v_groups_set );
 else
  for( Index v = 0 ; v < nv ; ++v )
   v_fvars.push_back( { v } );
 const Index nf = v_fvars.size();

 v_radix.assign( nf , {} );
 for( Index i = 0 ; i < nf ; ++i ) {
  double n = 1;
  for( auto v : v_fvars[ i ] ) {
   v_radix[ i ].push_back( Index( n ) );
   n *= v_Domain[ v ];
   }
  if( n > 1e6 )
   throw( std::invalid_argument( _prfx + "a group has more than 1e6 "
				 "states" ) );
  }
 v_vfact.assign( nv , {} );
 for( Index i = 0 ; i < nf ; ++i )
  for( auto v : v_fvars[ i ] )
   v_vfact[ v ].push_back( i );
 v_class.assign( nf , {} );
 v_nnodes.assign( nf , 0 );

 v_arcs.assign( no , {} );
 v_le.assign( no , {} );
 v_labof.assign( no , {} );
 v_lab.assign( nf , {} );
 v_sink.assign( nf , 0 );
 if( f_source )
  v_src.assign( nf , 0 );
 if( timed ) {
  v_step_arcs.assign( nf , 0 );
  v_keep.assign( nf , {} );
  }
 v_flow.resize( nf );
 for( Index i = 0 ; i < nf ; ++i )
  v_flow[ i ] = timed ? build_time_flow( i ) : build_group_flow( i );

 v_x.assign( no * T , nullptr );
 v_xpos.assign( no , {} );

 if( f_structure == kStar ) {
  build_star();
  }
 else {
  for( auto mcf : v_flow )
   add_nested_Block( mcf );

  // the AbstractBlock of the operators: Y_o, or x_{o,t}
  f_YB = new AbstractBlock( this );
  v_Y = & v_xstore.emplace_back( no * T );
  for( Index k = 0 ; k < v_Y->size() ; ++k ) {
   ( *v_Y )[ k ].set_type( timed ? ColVariable::kBinary
			         : ColVariable::kNatural , eNoMod );
   v_x[ k ] = & ( *v_Y )[ k ];
   }
  f_YB->add_static_variable( *v_Y , "x" );
  for( Index o = 0 ; o < no ; ++o )
   v_xpos[ o ] = { & f_Yobj , o , no };

  if( ! timed ) {
   // Y_o <= U_o [see the class comments], one per operator so that a new
   // cost changes its own
   v_UB = & v_ubstore.emplace_back( no );
   for( Index o = 0 ; o < no ; ++o ) {
    ( *v_UB )[ o ].set_variable( v_x[ o ] , eNoMod );
    ( *v_UB )[ o ].set_lhs( 0 , eNoMod );
    ( *v_UB )[ o ].set_rhs( count_bound( o ) , eNoMod );
    }
   f_YB->add_static_constraint( *v_UB , "UB" );

   // the list of the landmark rows, filled with the abstract constraints
   if( f_lmrows && ( f_structure != kStar ) )
    f_YB->add_dynamic_constraint( v_lmrow , "Landmark" );

   // the list of the transport rows, filled by add_transport_rows()
   if( f_structure != kStar )
    f_YB->add_dynamic_constraint( v_trow , "Transport" );

   // the list of the pair rows, filled by generate_dynamic_constraints()
   if( f_pairs && ( f_structure != kStar ) )
    f_YB->add_dynamic_constraint( v_prow , "Pair" );

   // the Variable of the visit rows, the rows with the abstract constraints
   if( f_visits )
    build_visit_rows();
   }
  else {
   // sum_o x_{o,t} <= 1 for each step t
   v_step = & v_rstore.emplace_back( T );
   for( Index t = 0 ; t < T ; ++t ) {
    LinearFunction::v_coeff_pair coeffs( no );
    for( Index o = 0 ; o < no ; ++o )
     coeffs[ o ] = { v_x[ o + t * no ] , 1.0 };
    ( *v_step )[ t ].set_lhs( -Inf< double >() , eNoMod );
    ( *v_step )[ t ].set_rhs( 1 , eNoMod );
    ( *v_step )[ t ].set_function( new LinearFunction( std::move( coeffs ) ) ,
				   eNoMod );
    }
   f_YB->add_static_constraint( *v_step , "Step" );
   v_rows.push_back( v_step );
   }

  // the design Variable z_o, if there are design costs, with the rows
  // Y_o <= U_o z_o, or x_{o,t} <= z_o over a horizon
  if( ! v_DCost.empty() ) {
   v_Z = & v_xstore.emplace_back( no );
   for( auto & z : *v_Z )
    z.set_type( ColVariable::kBinary , eNoMod );
   f_YB->add_static_variable( *v_Z , "z" );
   auto & rows = v_rstore.emplace_back( no * T );
   for( Index k = 0 ; k < no * T ; ++k ) {
    const Index o = k % no;
    const double U = timed ? 1 : design_bound( o );
    if( U == Inf< double >() )
     throw( std::invalid_argument( _prfx + "the design rows need a finite "
				   "bound on the count of each operator" ) );
    LinearFunction::v_coeff_pair rc( 2 );
    rc[ 0 ] = { v_x[ k ] , 1.0 };
    rc[ 1 ] = { & ( *v_Z )[ o ] , -U };
    rows[ k ].set_lhs( -Inf< double >() , eNoMod );
    rows[ k ].set_rhs( 0 , eNoMod );
    rows[ k ].set_function( new LinearFunction( std::move( rc ) ) , eNoMod );
    }
   f_YB->add_static_constraint( rows , "Design" );
   v_rows.push_back( & rows );
   v_DRow = & rows;
   }

  // the Objective: the costs of the operators, with a coefficient for each
  // Variable, the k-th of v_Y, also when it is 0 so that it can be changed,
  // and then the design costs, that of z_o being the ( no * T + o )-th
  LinearFunction::v_coeff_pair coeffs( no * T );
  for( Index k = 0 ; k < no * T ; ++k )
   coeffs[ k ] = { v_x[ k ] , v_Ops[ k % no ].f_cost };
  if( v_Z )
   for( Index o = 0 ; o < no ; ++o )
    coeffs.emplace_back( & ( *v_Z )[ o ] , v_DCost[ o ] );
  f_Yobj.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
  f_Yobj.set_sense( Objective::eMin , eNoMod );
  f_YB->set_objective( & f_Yobj , eNoMod );

  add_nested_Block( f_YB );

  // the future cost of a stage: a PolyhedralFunction of the final state
  if( f_future ) {
   if( ! timed )
    throw( std::invalid_argument( _prfx + "the future cost needs a "
				  "horizon" ) );
   PolyhedralFunction::VarVector fs;
   fs.reserve( get_state_size() );
   for( Index v = 0 ; v < nv ; ++v )
    for( Index d = 0 ; d < v_Domain[ v ] ; ++d )
     fs.push_back( get_end_state_var( v , d ) );
   f_PFB = new PolyhedralFunctionBlock( this );
   auto & pf = f_PFB->get_PolyhedralFunction();
   pf.set_variables( std::move( fs ) );
   pf.set_PolyhedralFunction( {} , {} , 0 , true , eNoMod );
   add_nested_Block( f_PFB );
   }

  // an empty Objective of this Block, which LagrangianDualSolver accepts in
  // the father it decomposes, and a LagBFunction wants in its inner Block,
  // as that of a scenario of a TwoStageStochasticBlock is
  f_robj.set_function( new LinearFunction() , eNoMod );
  f_robj.set_sense( Objective::eMin , eNoMod );
  set_objective( & f_robj , eNoMod );
  }

 // the Variable of the disabled operators are fixed to 0
 for( Index k = 0 ; k < v_x.size() ; ++k )
  if( ! v_Avail[ k % no ] ) {
   v_x[ k ]->set_value( 0 );
   v_x[ k ]->is_fixed( true , eNoMod );
   }

 }  // end( PlanningBlock::build_structure )

/*--------------------------------------------------------------------------*/

namespace {

/// the operators of the landmarks of \p lms, each landmark once
std::vector< std::vector< Block::Index > > landmark_sets(
			  const std::vector< PlanningLMCut::Landmark > & lms )
{
 std::set< std::vector< Block::Index > > seen;
 std::vector< std::vector< Block::Index > > sets;
 for( const auto & l : lms )
  if( seen.insert( l.f_ops ).second )
   sets.push_back( l.f_ops );
 return( sets );
 }

/// the row sum_{ o in L } x_o >= 1 of landmark L into \p row
void landmark_row( FRowConstraint & row ,
		   const std::vector< Block::Index > & L ,
		   const std::vector< ColVariable * > & x )
{
 LinearFunction::v_coeff_pair coeffs;
 coeffs.reserve( L.size() );
 for( auto o : L )
  coeffs.emplace_back( x[ o ] , 1.0 );
 row.set_lhs( 1 , eNoMod );
 row.set_rhs( Inf< double >() , eNoMod );
 row.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_landmark_rows( void )
{
 if( ( ! f_lmrows ) || ( ! f_YB ) || is_timed() || ( f_structure == kStar ) )
  return;

 std::vector< PlanningLMCut::Landmark > lms;
 get_lmcut().compute( v_Init , & lms );
 v_lmset = landmark_sets( lms );
 std::list< FRowConstraint > rows( v_lmset.size() );
 auto it = rows.begin();
 for( Index i = 0 ; i < v_lmset.size() ; ++i , ++it ) {
  landmark_row( *it , v_lmset[ i ] , v_x );
  m_lmidx.emplace( v_lmset[ i ] , i );
  v_lmptr.push_back( & *it );
  v_lmact.push_back( i );
  }
 v_lmon.assign( v_lmset.size() , 1 );
 if( ! rows.empty() )
  f_YB->add_dynamic_constraints( v_lmrow , rows , eNoMod );

 }  // end( PlanningBlock::generate_landmark_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::update_landmark_rows( ModParam issueAMod )
{
 if( ( ! f_lmrows ) || ( ! ( AR & HasCns ) ) || ( ! f_YB ) || is_timed() ||
     ( f_structure == kStar ) )
  return;

 std::vector< PlanningLMCut::Landmark > lms;
 get_lmcut().compute( v_Init , & lms );
 auto sets = landmark_sets( lms );

 // the rows of the landmarks met before are kept, with left-hand side 1
 // if they are landmarks now and 0 otherwise (the operator counts being
 // non-negative, the row is then redundant), so that the matrix stays the
 // same; only a landmark never met adds a row
 const auto iAM = un_ModBlock( issueAMod );
 std::vector< Index > act;
 std::list< FRowConstraint > rows;
 for( auto & L : sets ) {
  const auto [ it , nw ] = m_lmidx.try_emplace( L , v_lmset.size() );
  if( nw ) {
   landmark_row( rows.emplace_back() , L , v_x );
   v_lmptr.push_back( & rows.back() );
   v_lmon.push_back( 1 );
   v_lmset.push_back( std::move( L ) );
   }
  else
   if( v_lmon[ it->second ] )
    v_lmon[ it->second ] = 2;  // on before and now
   else {
    v_lmptr[ it->second ]->set_lhs( 1 , iAM );
    v_lmon[ it->second ] = 1;
    }
  act.push_back( it->second );
  }
 for( auto i : v_lmact )
  if( v_lmon[ i ] == 1 ) {  // on before, off now
   v_lmptr[ i ]->set_lhs( 0 , iAM );
   v_lmon[ i ] = 0;
   }
 for( auto i : act )
  v_lmon[ i ] = 1;
 v_lmact = std::move( act );

 if( ! rows.empty() )
  f_YB->add_dynamic_constraints( v_lmrow , rows , iAM );

 }  // end( PlanningBlock::update_landmark_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::build_visit_rows( void )
{
 const Index nv = get_NVars();
 const Index no = get_NOps();
 using Fact = std::pair< Index , Index >;

 // the entries E( v , d ): the operators with an effect ( v , p , d ),
 // p != d, p = -1 included; the variables with an effect of p = -1
 std::vector< std::vector< std::vector< Index > > > entry( nv );
 for( Index v = 0 ; v < nv ; ++v )
  entry[ v ].resize( v_Domain[ v ] );
 std::vector< bool > undef( nv , false );
 for( Index o = 0 ; o < no ; ++o )
  for( const auto & e : v_Ops[ o ].f_effect )
   if( e.f_pre != int( e.f_post ) ) {
    entry[ e.f_var ][ e.f_post ].push_back( o );
    if( e.f_pre < 0 )
     undef[ e.f_var ] = true;
    }

 // the no-revisit variables: no effect of p = -1, and an acyclic domain
 // transition graph or a leaf (no prevail condition on it, and every
 // operator that changes it changes nothing else)
 std::vector< bool > prevail( nv , false ) , mixed( nv , false );
 std::vector< std::vector< std::vector< Index > > > dtg( nv );
 for( Index v = 0 ; v < nv ; ++v )
  dtg[ v ].resize( v_Domain[ v ] );
 for( const auto & op : v_Ops ) {
  for( const auto & [ w , d ] : op.f_prevail )
   prevail[ w ] = true;
  if( op.f_effect.size() > 1 )
   for( const auto & e : op.f_effect )
    mixed[ e.f_var ] = true;
  for( const auto & e : op.f_effect )
   if( ( e.f_pre >= 0 ) && ( e.f_pre != int( e.f_post ) ) )
    dtg[ e.f_var ][ e.f_pre ].push_back( e.f_post );
  }
 const auto acyclic = [ & ]( Index v ) {
  // a depth-first search, 1 on the stack and 2 done
  std::vector< char > color( v_Domain[ v ] , 0 );
  std::vector< std::pair< Index , Index > > stack;
  for( Index r = 0 ; r < v_Domain[ v ] ; ++r ) {
   if( color[ r ] )
    continue;
   color[ r ] = 1;
   stack.emplace_back( r , 0 );
   while( ! stack.empty() ) {
    auto & [ n , k ] = stack.back();
    if( k < dtg[ v ][ n ].size() ) {
     const Index m = dtg[ v ][ n ][ k++ ];
     if( color[ m ] == 1 )
      return( false );
     if( color[ m ] == 0 ) {
      color[ m ] = 1;
      stack.emplace_back( m , 0 );
      }
     }
    else {
     color[ n ] = 2;
     stack.pop_back();
     }
    }
   }
  return( true );
  };
 std::vector< bool > nr( nv , false );
 for( Index v = 0 ; v < nv ; ++v )
  nr[ v ] = ( ! undef[ v ] ) &&
            ( ( ( ! prevail[ v ] ) && ( ! mixed[ v ] ) ) || acyclic( v ) );

 // the users of each fact: the operators that require it and keep it, by
 // a prevail condition or an effect that sets the value it requires
 std::map< Fact , std::vector< Index > > users;
 for( Index o = 0 ; o < no ; ++o ) {
  for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
   users[ { w , d } ].push_back( o );
  for( const auto & e : v_Ops[ o ].f_effect )
   if( e.f_pre == int( e.f_post ) )
    users[ { e.f_var , e.f_post } ].push_back( o );
  }

 // the value of v that operator o requires, -1 if none
 const auto needs = [ & ]( Index o , Index v ) -> int {
  for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
   if( w == v )
    return( int( d ) );
  for( const auto & e : v_Ops[ o ].f_effect )
   if( e.f_var == v )
    return( e.f_pre );
  return( -1 );
  };

 v_vvar.clear();
 v_vdesc.clear();
 v_vbigm.assign( no , {} );

 // the no-revisit rows
 for( Index v = 0 ; v < nv ; ++v )
  if( nr[ v ] )
   for( Index d = 0 ; d < v_Domain[ v ] ; ++d )
    if( ! entry[ v ][ d ].empty() )
     v_vdesc.push_back( { VisitRow::kNoRevisit , v , d , 0 ,
			  entry[ v ][ d ] } );

 for( const auto & [ fact , ops ] : users ) {
  const auto [ v , d ] = fact;
  const Index y = v_vvar.size();
  v_vvar.push_back( { v , d , false } );
  v_vdesc.push_back( { VisitRow::kVisit , v , d , y , entry[ v ][ d ] } );

  // the users that change a no-revisit variable u from b, by ( u , b )
  std::map< Fact , std::vector< Index > > groups;
  for( auto o : ops )
   for( const auto & e : v_Ops[ o ].f_effect )
    if( nr[ e.f_var ] && ( e.f_pre >= 0 ) && ( e.f_pre != int( e.f_post ) ) )
     groups[ { e.f_var , Index( e.f_pre ) } ].push_back( o );

  std::vector< bool > covered( no , false );
  Index yre = Inf< Index >();
  for( const auto & [ ub , g ] : groups ) {
   const auto [ u , b ] = ub;
   v_vdesc.push_back( { VisitRow::kGroup , u , b , y , g } );
   for( auto o : g )
    covered[ o ] = true;

   // the re-entry rows: the users of g that set u to c, if every producer
   // of u = b requires v at a value other than d or changes u from c
   std::map< Index , std::vector< Index > > byc;
   for( auto o : g )
    for( const auto & e : v_Ops[ o ].f_effect )
     if( e.f_var == u )
      byc[ e.f_post ].push_back( o );
   for( const auto & [ c , gc ] : byc ) {
    bool all = true;
    for( auto p : entry[ u ][ b ] ) {
     const int vp = needs( p , v );
     if( ( ( vp < 0 ) || ( vp == int( d ) ) ) &&
	 ( needs( p , u ) != int( c ) ) )
      all = false;
     }
    if( ! all )
     continue;
    if( yre == Inf< Index >() ) {
     yre = v_vvar.size();
     v_vvar.push_back( { v , d , true } );
     v_vdesc.push_back( { VisitRow::kEntry , v , d , yre , entry[ v ][ d ] } );
     }
    v_vdesc.push_back( { VisitRow::kReEntry , u , b , yre , gc } );
    }
   }

  // the big-M rows of the users not in a group
  for( auto o : ops )
   if( ! covered[ o ] ) {
    v_vbigm[ o ].push_back( v_vdesc.size() );
    v_vdesc.push_back( { VisitRow::kBigM , v , d , y , { o } } );
    }
  }

 if( v_vvar.empty() )  // the no-revisit rows alone, if any
  return;
 v_yvis = & v_xstore.emplace_back( v_vvar.size() );
 for( auto & y : *v_yvis )
  y.set_type( ColVariable::kBinary , eNoMod );
 f_YB->add_static_variable( *v_yvis , "y" );

 }  // end( PlanningBlock::build_visit_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_visit_rows( void )
{
 if( v_vdesc.empty() )
  return;

 v_vrow = & v_rstore.emplace_back( v_vdesc.size() );
 for( Index k = 0 ; k < v_vdesc.size() ; ++k ) {
  const auto & r = v_vdesc[ k ];
  // the no-revisit rows have no y
  ColVariable * y = ( r.f_kind == VisitRow::kNoRevisit ) ? nullptr
                    : & ( *v_yvis )[ r.f_y ];
  LinearFunction::v_coeff_pair coeffs;
  coeffs.reserve( r.f_ops.size() + 1 );
  const bool yfirst = ( r.f_kind == VisitRow::kVisit ) ||
                      ( r.f_kind == VisitRow::kEntry );
  if( yfirst )
   coeffs.emplace_back( y , 1.0 );
  for( auto o : r.f_ops )
   coeffs.emplace_back( v_x[ o ] , yfirst ? -1.0 : 1.0 );
  if( ( r.f_kind == VisitRow::kGroup ) || ( r.f_kind == VisitRow::kReEntry ) )
   coeffs.emplace_back( y , -1.0 );
  if( r.f_kind == VisitRow::kBigM ) {
   const double U = count_bound( r.f_ops.front() );
   coeffs.emplace_back( y , U < Inf< double >() ? -U : 0 );
   }
  auto & row = ( *v_vrow )[ k ];
  row.set_lhs( -Inf< double >() , eNoMod );
  row.set_rhs( visit_rhs( r ) , eNoMod );
  row.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
  }
 f_YB->add_static_constraint( *v_vrow , "Visit" );
 v_rows.push_back( v_vrow );

 }  // end( PlanningBlock::generate_visit_rows )

/*--------------------------------------------------------------------------*/

double PlanningBlock::visit_rhs( const VisitRow & r ) const
{
 const double at = ( v_Init[ r.f_var ] == r.f_value ) ? 1 : 0;
 switch( r.f_kind ) {
  case( VisitRow::kVisit ):
  case( VisitRow::kReEntry ):
   return( at );
  case( VisitRow::kNoRevisit ):
   return( 1 - at );
  case( VisitRow::kBigM ):
   return( count_bound( r.f_ops.front() ) < Inf< double >()
	   ? 0 : Inf< double >() );
  default:
   return( 0 );
  }
 }  // end( PlanningBlock::visit_rhs )

/*--------------------------------------------------------------------------*/

void PlanningBlock::update_visit_rows( ModParam issueAMod )
{
 if( ! v_vrow )
  return;
 for( Index k = 0 ; k < v_vdesc.size() ; ++k ) {
  const auto kind = v_vdesc[ k ].f_kind;
  if( ( kind != VisitRow::kVisit ) && ( kind != VisitRow::kNoRevisit ) &&
      ( kind != VisitRow::kReEntry ) )
   continue;
  auto & row = ( *v_vrow )[ k ];
  if( const double r = visit_rhs( v_vdesc[ k ] ) ; r != row.get_rhs() )
   row.set_rhs( r , issueAMod );
  }
 }  // end( PlanningBlock::update_visit_rows )

/*--------------------------------------------------------------------------*/

namespace {

/// the maximum flow from s to t in the graph of the capacities cap, an
/// n x n matrix by rows, which becomes the residual one; the shortest
/// augmenting paths (Edmonds and Karp), the graphs being small
double max_flow( std::vector< double > & cap , std::size_t n ,
		 std::size_t s , std::size_t t )
{
 static constexpr double eps = 1e-12;
 double flow = 0;
 std::vector< std::size_t > pred( n );
 std::vector< std::size_t > queue( n );
 for( ;; ) {
  std::fill( pred.begin() , pred.end() , n );
  pred[ s ] = s;
  std::size_t head = 0 , tail = 0;
  queue[ tail++ ] = s;
  while( ( head < tail ) && ( pred[ t ] == n ) ) {
   const auto i = queue[ head++ ];
   for( std::size_t j = 0 ; j < n ; ++j )
    if( ( pred[ j ] == n ) && ( cap[ i * n + j ] > eps ) ) {
     pred[ j ] = i;
     queue[ tail++ ] = j;
     }
   }
  if( pred[ t ] == n )
   return( flow );
  double d = Inf< double >();
  for( auto j = t ; j != s ; j = pred[ j ] )
   d = std::min( d , cap[ pred[ j ] * n + j ] );
  for( auto j = t ; j != s ; j = pred[ j ] ) {
   cap[ pred[ j ] * n + j ] -= d;
   cap[ j * n + pred[ j ] ] += d;
   }
  flow += d;
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PlanningBlock::transport_pairs( void )
{
 if( f_tpair )
  return;

 const Index nv = get_NVars();
 const Index no = get_NOps();

 // the value of each variable that o fixes after its application, and the
 // one it requires before, -1 if none; an effect that sets the value it
 // requires is a prevail condition. A variable that a conditional effect of
 // o changes is not fixed by o, and one that o does not change is fixed,
 // after a conditional effect, also by the conditions of the effect: the
 // facts fixed after each producing effect are after[ k ], k being o for
 // the unconditional effects of o
 std::vector< std::vector< std::pair< Index , Index > > > after( no );
 std::vector< std::vector< std::pair< Index , Index > > > before( no );
 v_veff.assign( nv , {} );
 // the producers of each fact, with the place in after of the facts fixed
 // after them, and its consumers, the operators all whose effects on its
 // variable are unconditional
 std::map< std::pair< Index , Index > ,
	   std::vector< std::pair< Index , Index > > > prod;
 std::map< std::pair< Index , Index > , std::vector< Index > > cons;
 std::vector< char > cvar( nv , 0 ) , touched( nv , 0 );
 for( Index o = 0 ; o < no ; ++o ) {
  const auto & op = v_Ops[ o ];
  for( const auto & e : op.f_effect ) {
   touched[ e.f_var ] = 1;
   if( ! e.f_cond.empty() )
    cvar[ e.f_var ] = 1;
   }
  for( const auto & [ w , d ] : op.f_prevail )
   if( ! is_derived( w ) ) {  // a derived variable carries nothing
    after[ o ].emplace_back( w , d );
    before[ o ].emplace_back( w , d );
    }
  for( const auto & e : op.f_effect ) {
   if( e.f_cond.empty() && ( ! cvar[ e.f_var ] ) )
    after[ o ].emplace_back( e.f_var , e.f_post );
   if( e.f_pre >= 0 )
    before[ o ].emplace_back( e.f_var , Index( e.f_pre ) );
   }
  std::sort( after[ o ].begin() , after[ o ].end() );
  after[ o ].erase( std::unique( after[ o ].begin() , after[ o ].end() ) ,
		    after[ o ].end() );
  std::sort( before[ o ].begin() , before[ o ].end() );
  for( const auto & e : op.f_effect ) {
   if( e.f_pre == int( e.f_post ) )
    continue;
   v_veff[ e.f_var ].push_back( { int( o ) , e.f_pre , int( e.f_post ) } );
   Index k = o;
   if( ! e.f_cond.empty() ) {
    // after a conditional effect: what o fixes, and the conditions on the
    // variables that o does not change
    k = after.size();
    auto fx = after[ o ];
    for( const auto & [ w , d ] : e.f_cond )
     if( ! touched[ w ] )
      fx.emplace_back( w , d );
    std::sort( fx.begin() , fx.end() );
    fx.erase( std::unique( fx.begin() , fx.end() ) , fx.end() );
    after.push_back( std::move( fx ) );
    }
   prod[ { e.f_var , e.f_post } ].emplace_back( o , k );
   if( ( e.f_pre >= 0 ) && ( ! cvar[ e.f_var ] ) )
    cons[ { e.f_var , Index( e.f_pre ) } ].push_back( o );
   }
  for( const auto & e : op.f_effect )
   touched[ e.f_var ] = cvar[ e.f_var ] = 0;
  }

 auto value = []( const std::vector< std::pair< Index , Index > > & vals ,
		  Index v ) -> int {
  auto it = std::lower_bound( vals.begin() , vals.end() ,
			      std::make_pair( v , Index( 0 ) ) );
  return( ( ( it != vals.end() ) && ( it->first == v ) ) ?
	  int( it->second ) : -1 );
  };

 static const std::vector< std::pair< Index , Index > > none;
 v_tpair.clear();
 m_tpair.clear();
 for( const auto & [ fact , cs ] : cons ) {
  const auto [ u , b ] = fact;
  const auto pit = prod.find( fact );
  const auto & ps = ( pit == prod.end() ) ? none : pit->second;
  // the variables some consumer requires, and every producer fixes
  std::set< Index > vs;
  for( auto o : cs )
   for( const auto & [ v , a ] : before[ o ] )
    if( v != u )
     vs.insert( v );
  for( const auto & [ o , k ] : ps )
   for( auto it = vs.begin() ; it != vs.end() ; )
    if( value( after[ k ] , *it ) < 0 )
     it = vs.erase( it );
    else
     ++it;
  for( auto v : vs ) {
   TransportPair P{ u , b , v , {} , {} };
   for( const auto & [ o , k ] : ps )
    P.v_src.emplace_back( o , Index( value( after[ k ] , v ) ) );
   for( auto o : cs )
    if( const int a = value( before[ o ] , v ) ; a >= 0 )
     P.v_snk.emplace_back( o , Index( a ) );
   m_tpair.emplace( std::array< Index , 3 >{ u , b , v } , v_tpair.size() );
   v_tpair.push_back( std::move( P ) );
   }
  }
 f_tpair = true;

 }  // end( PlanningBlock::transport_pairs )

/*--------------------------------------------------------------------------*/

void PlanningBlock::separate_transport_rows(
				 const std::vector< double > & Y ,
				 std::vector< TransportCut > & cuts ,
				 double eps )
{
 if( Y.size() < get_NOps() )
  throw( std::invalid_argument( "PlanningBlock::separate_transport_rows: "
				"fewer counts than operators" ) );
 transport_pairs();

 std::set< TransportCut > found( cuts.begin() , cuts.end() );
 std::vector< double > w , cap;
 for( const auto & P : v_tpair ) {
  const Index nd = v_Domain[ P.f_v ];
  // w_a = t_a - s_a - [ s( u ) = b ] [ s( v ) = a ], and the effects
  // ( v , -1 , q ) enter S whenever q is in S, i.e., they are in w too
  w.assign( nd , 0 );
  for( const auto & [ o , a ] : P.v_snk )
   w[ a ] += Y[ o ];
  for( const auto & [ o , a ] : P.v_src )
   w[ a ] -= Y[ o ];
  if( v_Init[ P.f_u ] == P.f_b )
   w[ v_Init[ P.f_v ] ] -= 1;
  for( const auto & [ o , p , q ] : v_veff[ P.f_v ] )
   if( p < 0 )
    w[ q ] -= Y[ o ];
  double wp = 0;
  for( auto x : w )
   wp += std::max( x , 0.0 );
  if( wp <= eps )
   continue;

  // the minimum cut: source -> a of capacity w_a^+, a -> sink of capacity
  // w_a^-, and q -> p of capacity Y_o for an effect ( v , p , q ), so that
  // S, the side of the source, pays the entries into it
  const std::size_t n = nd + 2;
  const std::size_t s = nd , t = nd + 1;
  cap.assign( n * n , 0 );
  for( Index a = 0 ; a < nd ; ++a )
   if( w[ a ] > 0 )
    cap[ s * n + a ] = w[ a ];
   else
    cap[ a * n + t ] = - w[ a ];
  for( const auto & [ o , p , q ] : v_veff[ P.f_v ] )
   if( ( p >= 0 ) && ( Y[ o ] > 0 ) )
    cap[ std::size_t( q ) * n + std::size_t( p ) ] += Y[ o ];
  if( wp - max_flow( cap , n , s , t ) <= eps )
   continue;

  // S: the values reached from the source in the residual graph
  std::vector< char > in( n , 0 );
  std::vector< std::size_t > stack = { s };
  in[ s ] = 1;
  while( ! stack.empty() ) {
   const auto i = stack.back();
   stack.pop_back();
   for( std::size_t j = 0 ; j < n ; ++j )
    if( ( ! in[ j ] ) && ( cap[ i * n + j ] > 1e-12 ) ) {
     in[ j ] = 1;
     stack.push_back( j );
     }
   }
  TransportCut c{ P.f_u , P.f_b , P.f_v , {} };
  for( Index a = 0 ; a < nd ; ++a )
   if( in[ a ] )
    c.f_S.push_back( a );
  if( c.f_S.empty() || s_tcut.contains( c ) || ( ! found.insert( c ).second ) )
   continue;
  cuts.push_back( std::move( c ) );
  }
 }  // end( PlanningBlock::separate_transport_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::transport_row( FRowConstraint & row ,
				   const TransportCut & c ) const
{
 const auto it = m_tpair.find( { c.f_u , c.f_b , c.f_v } );
 if( it == m_tpair.end() )
  throw( std::invalid_argument( "PlanningBlock::add_transport_rows: no "
				"transport row for this fact and variable" ) );
 const auto & P = v_tpair[ it->second ];
 auto inS = [ & c ]( Index a ) {
  return( std::binary_search( c.f_S.begin() , c.f_S.end() , a ) );
  };

 std::map< Index , double > coef;
 for( const auto & [ o , a ] : P.v_snk )
  if( inS( a ) )
   coef[ o ] += 1;
 for( const auto & [ o , a ] : P.v_src )
  if( inS( a ) )
   coef[ o ] -= 1;
 for( const auto & [ o , p , q ] : v_veff[ c.f_v ] )
  if( inS( q ) && ( ( p < 0 ) || ( ! inS( p ) ) ) )
   coef[ o ] -= 1;

 LinearFunction::v_coeff_pair coeffs;
 for( const auto & [ o , a ] : coef )
  if( a != 0 )
   coeffs.emplace_back( v_x[ o ] , a );
 row.set_lhs( -Inf< double >() , eNoMod );
 row.set_rhs( transport_rhs( c ) , eNoMod );
 row.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );

 }  // end( PlanningBlock::transport_row )

/*--------------------------------------------------------------------------*/

void PlanningBlock::add_transport_rows(
			    const std::vector< TransportCut > & cuts ,
			    ModParam issueAMod )
{
 if( ( ! f_YB ) || is_timed() || ( f_structure == kStar ) )
  return;
 transport_pairs();

 std::list< FRowConstraint > rows;
 for( const auto & c : cuts ) {
  if( s_tcut.contains( c ) )
   continue;
  transport_row( rows.emplace_back() , c );
  s_tcut.insert( c );
  v_tptr.push_back( & rows.back() );
  v_tcut.push_back( c );
  }
 if( ! rows.empty() )
  f_YB->add_dynamic_constraints( v_trow , rows , un_ModBlock( issueAMod ) );

 }  // end( PlanningBlock::add_transport_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::update_transport_rows( ModParam issueAMod )
{
 for( Index i = 0 ; i < v_tcut.size() ; ++i )
  if( const double r = transport_rhs( v_tcut[ i ] ) ;
      r != v_tptr[ i ]->get_rhs() )
   v_tptr[ i ]->set_rhs( r , issueAMod );

 }  // end( PlanningBlock::update_transport_rows )

/*--------------------------------------------------------------------------*/

void PlanningBlock::build_star( void )
{
 const Index nv = get_NVars();
 const Index no = get_NOps();
 const Index T = f_horizon;

 v_center = v_center_set.empty() ? default_center() : v_center_set;
 std::vector< bool > inC( nv , false );
 for( auto v : v_center )
  inC[ v ] = true;

 // the owner of each operator: the leaf whose variable it changes, if it
 // changes no other and reads only that and the center, and else -1, the
 // master
 v_owner.assign( no , -1 );
 for( Index o = 0 ; o < no ; ++o ) {
  int lf = -1;
  bool ok = true;
  for( const auto & e : v_Ops[ o ].f_effect )
   if( e.f_pre != int( e.f_post ) ) {
    if( inC[ e.f_var ] || ( ( lf >= 0 ) && ( Index( lf ) != e.f_var ) ) )
     ok = false;
    lf = int( e.f_var );
    }
  if( ( ! ok ) || ( lf < 0 ) )
   continue;
  const auto reads = [ & ]( Index w ) {
   return( inC[ w ] || ( w == Index( lf ) ) );
   };
  for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
   ok = ok && reads( w );
  for( const auto & e : v_Ops[ o ].f_effect )
   ok = ok && reads( e.f_var );
  if( ok )
   v_owner[ o ] = lf;
  }

 // the center: its flows in one AbstractBlock, the master with this Block,
 // with an empty Objective, which a LagBFunction wants in every Block
 f_center = new AbstractBlock( this );
 for( auto v : v_center )
  f_center->add_nested_Block( v_flow[ v ] );
 f_cobj.set_function( new LinearFunction() , eNoMod );
 f_cobj.set_sense( Objective::eMin , eNoMod );
 f_center->set_objective( & f_cobj , eNoMod );
 add_nested_Block( f_center );

 // the Variable of this Block: the x of the operators of the master, and
 // the copies of the values of the center that the leaf operators read
 std::vector< Index > loc( no , 0 );
 f_nmaster = 0;
 for( Index o = 0 ; o < no ; ++o )
  if( v_owner[ o ] < 0 )
   loc[ o ] = f_nmaster++;
 for( Index o = 0 ; o < no ; ++o )
  if( v_owner[ o ] >= 0 ) {
   const auto copy = [ & ]( Index w , Index d ) {
    if( inC[ w ] && ( ! m_copy.count( { w , d } ) ) ) {
     m_copy[ { w , d } ] = v_copy.size();
     v_copy.emplace_back( w , d );
     }
    };
   for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
    copy( w , d );
   for( const auto & e : v_Ops[ o ].f_effect )
    if( e.f_pre == int( e.f_post ) )
     copy( e.f_var , e.f_post );
   }
 v_rx.assign( ( f_nmaster + v_copy.size() ) * T , ColVariable() );
 for( Index k = 0 ; k < v_rx.size() ; ++k )
  v_rx[ k ].set_type( k < f_nmaster * T ? ColVariable::kBinary
		                        : ColVariable::kNonNegative , eNoMod );
 add_static_variable( v_rx , "x" );

 LinearFunction::v_coeff_pair coeffs( f_nmaster * T );
 for( Index o = 0 ; o < no ; ++o )
  if( v_owner[ o ] < 0 ) {
   v_xpos[ o ] = { & f_robj , loc[ o ] , f_nmaster };
   for( Index t = 0 ; t < T ; ++t ) {
    auto x = & v_rx[ loc[ o ] + t * f_nmaster ];
    v_x[ o + t * no ] = x;
    coeffs[ loc[ o ] + t * f_nmaster ] = { x , v_Ops[ o ].f_cost };
    }
   }
 f_robj.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
 f_robj.set_sense( Objective::eMin , eNoMod );
 set_objective( & f_robj , eNoMod );

 // one AbstractBlock per leaf: its flow, the x of its operators, which are
 // continuous since, given the master, the flow is integer, and their costs
 v_leafblk.assign( nv , Inf< Index >() );
 for( Index v = 0 ; v < nv ; ++v ) {
  if( inC[ v ] )
   continue;
  auto lb = new AbstractBlock( this );
  lb->add_nested_Block( v_flow[ v ] );

  std::vector< Index > own;
  for( Index o = 0 ; o < no ; ++o )
   if( v_owner[ o ] == int( v ) )
    own.push_back( o );
  const Index nl = own.size();
  auto & lx = v_xstore.emplace_back( nl * T );
  for( auto & x : lx )
   x.set_type( ColVariable::kNonNegative , eNoMod );
  lb->add_static_variable( lx , "x" );

  auto & obj = v_lobj.emplace_back();
  LinearFunction::v_coeff_pair lc( nl * T );
  for( Index j = 0 ; j < nl ; ++j ) {
   const Index o = own[ j ];
   v_xpos[ o ] = { & obj , j , nl };
   for( Index t = 0 ; t < T ; ++t ) {
    v_x[ o + t * no ] = & lx[ j + t * nl ];
    lc[ j + t * nl ] = { & lx[ j + t * nl ] , v_Ops[ o ].f_cost };
    }
   }
  obj.set_function( new LinearFunction( std::move( lc ) ) , eNoMod );
  obj.set_sense( Objective::eMin , eNoMod );
  lb->set_objective( & obj , eNoMod );

  v_leafblk[ v ] = get_number_nested_Blocks();
  add_nested_Block( lb );
  }
 }  // end( PlanningBlock::build_star )

/*--------------------------------------------------------------------------*/

void PlanningBlock::group_transitions( const std::vector< Index > & P ,
				       std::vector< Trans > & trans ,
				       std::vector< bool > & leo ,
				       std::vector< double > & sinkc ) const
{
 const Index no = get_NOps();
 std::vector< Index > radix( P.size() );
 Index N = 1;
 for( Index k = 0 ; k < P.size() ; ++k ) {
  radix[ k ] = N;
  N *= v_Domain[ P[ k ] ];
  }

 // the position in P of variable v, P.size() if it is not there
 const auto pos = [ & ]( Index v ) {
  return( Index( std::find( P.begin() , P.end() , v ) - P.begin() ) );
  };
 // the value of the k-th variable of P in node n
 const auto val = [ & ]( Index n , Index k ) {
  return( ( n / radix[ k ] ) % v_Domain[ P[ k ] ] );
  };

 // the mutexes, if the graphs are disambiguated and the goal is hard
 // (none with conditional effects or axioms [see prune_task()])
 const PlanningH2 * mx = ( f_h2dis && f_h2mx && ( f_gpen <= 0 ) &&
			   ( ! f_condeff ) && v_Layer.empty() ) ?
                         f_h2mx.get() : nullptr;

 // with the mutexes, whether the facts of each node contain one, and
 // whether those of node n contain one with a fact of f, a fact of a
 // variable of P in f agreeing with n
 std::vector< char > bad;
 if( mx ) {
  bad.assign( N , 0 );
  for( Index n = 0 ; n < N ; ++n )
   for( Index k = 0 ; ( k < P.size() ) && ( ! bad[ n ] ) ; ++k )
    for( Index h = k ; h < P.size() ; ++h )
     if( mx->is_mutex( P[ k ] , val( n , k ) , P[ h ] , val( n , h ) ) ) {
      bad[ n ] = 1;
      break;
      }
  }
 const auto clash = [ & ]( Index n , const std::vector< Prevail > & f ) {
  if( bad[ n ] )
   return( true );
  for( Index k = 0 ; k < P.size() ; ++k )
   for( const auto & [ w , e ] : f )
    if( ( w != P[ k ] ) && mx->is_mutex( P[ k ] , val( n , k ) , w , e ) )
     return( true );
  return( false );
  };

 // the transitions of each operator that changes some variable of P: an
 // arc from each node where o can be applied to each one it can lead to,
 // if it is another one; if o can leave the node as it is, the flow on its
 // arcs is at most its count; with the mutexes, the node before o and its
 // preconditions, and the node after o and the facts true after it, have
 // none. With conditional effects, an effect on a variable of P is false
 // at n if a condition disagrees with n or with pre( o ), sure if each
 // agrees with n or is in pre( o ), and open otherwise: the values of the
 // variable after o are those of the last sure effect on it (its value in
 // n if none) and of the open ones after it, and o leads to each node of
 // their product [see the class comments]
 trans.assign( no , {} );
 leo.assign( no , false );
 std::vector< Prevail > pre , post;
 std::vector< int > opre( get_NVars() , -1 );     // pre( o ), -1 if none
 std::vector< std::vector< Index > > Q( P.size() );  // the values after o
 for( Index o = 0 ; o < no ; ++o ) {
  const auto & op = v_Ops[ o ];
  if( std::none_of( op.f_effect.begin() , op.f_effect.end() ,
		    [ & ]( const Effect & e ) {
		     return( ( e.f_pre != int( e.f_post ) ) &&
			     ( pos( e.f_var ) < P.size() ) ); } ) )
   continue;  // o changes no variable of P

  if( mx ) {
   pre = op.f_prevail;
   post = op.f_prevail;
   for( const auto & e : op.f_effect ) {
    if( e.f_pre >= 0 )
     pre.emplace_back( e.f_var , Index( e.f_pre ) );
    post.emplace_back( e.f_var , e.f_post );
    }
   }

  if( f_condeff ) {
   for( const auto & [ w , d ] : op.f_prevail )
    opre[ w ] = int( d );
   for( const auto & e : op.f_effect )
    if( e.f_pre >= 0 )
     opre[ e.f_var ] = e.f_pre;
   }

  for( Index n = 0 ; n < N ; ++n ) {
   bool ok = true;
   for( const auto & [ w , d ] : op.f_prevail )
    if( const Index k = pos( w ) ; ( k < P.size() ) && ( val( n , k ) != d ) )
     ok = false;
   Index m = n;
   for( const auto & e : op.f_effect )
    if( const Index k = pos( e.f_var ) ; k < P.size() ) {
     if( ( e.f_pre >= 0 ) && ( val( n , k ) != Index( e.f_pre ) ) )
      ok = false;
     if( ! f_condeff )
      m = m - val( n , k ) * radix[ k ] + e.f_post * radix[ k ];
     }
   if( ( ! ok ) || ( mx && clash( n , pre ) ) )
    continue;
   if( ! f_condeff ) {
    if( mx && clash( m , post ) )
     continue;
    if( m == n )
     leo[ o ] = true;
    else
     trans[ o ].emplace_back( n , m );
    continue;
    }

   // the possible values of each variable of P after o
   for( Index k = 0 ; k < P.size() ; ++k )
    Q[ k ].assign( 1 , val( n , k ) );
   for( const auto & e : op.f_effect ) {
    const Index k = pos( e.f_var );
    if( k >= P.size() )
     continue;
    bool sure = true , fires = true;
    for( const auto & [ w , d ] : e.f_cond ) {
     if( const Index h = pos( w ) ; h < P.size() ) {
      if( val( n , h ) != d )
       fires = false;
      }
     else
      if( opre[ w ] >= 0 ) {
       if( Index( opre[ w ] ) != d )
	fires = false;
       }
      else
       sure = false;
     }
    if( ! fires )
     continue;
    if( sure )
     Q[ k ].assign( 1 , e.f_post );
    else
     if( std::find( Q[ k ].begin() , Q[ k ].end() , e.f_post ) ==
	 Q[ k ].end() )
      Q[ k ].push_back( e.f_post );
    }

   // the nodes of their product, by an odometer over the Q[ k ]
   std::vector< Index > it( P.size() , 0 );
   for( ;; ) {
    Index m2 = 0;
    for( Index k = 0 ; k < P.size() ; ++k )
     m2 += Q[ k ][ it[ k ] ] * radix[ k ];
    if( ! ( mx && clash( m2 , post ) ) ) {
     if( m2 == n )
      leo[ o ] = true;
     else
      trans[ o ].emplace_back( n , m2 );
     }
    Index k = 0;
    while( ( k < P.size() ) && ( ++it[ k ] == Q[ k ].size() ) )
     it[ k++ ] = 0;
    if( k == P.size() )
     break;
    }
   }

  if( f_condeff ) {
   for( const auto & [ w , d ] : op.f_prevail )
    opre[ w ] = -1;
   for( const auto & e : op.f_effect )
    opre[ e.f_var ] = -1;
   }
  }

 // the arcs into the sink: open from the nodes that agree with the goal,
 // unless, with the mutexes, they have one with a fact of the goal; the
 // others are closed, or with a soft goal cost the penalty
 std::vector< int > goal( get_NVars() , -1 );
 for( const auto & [ v , d ] : v_Goal )
  if( ! is_derived( v ) )  // the derived facts are dropped
   goal[ v ] = int( d );
 sinkc.assign( N , 0 );
 for( Index n = 0 ; n < N ; ++n ) {
  bool agree = true;
  for( Index k = 0 ; k < P.size() ; ++k )
   if( ( goal[ P[ k ] ] >= 0 ) && ( val( n , k ) != Index( goal[ P[ k ] ] ) ) )
    agree = false;
  if( ! agree )
   sinkc[ n ] = ( f_gpen > 0 ) ? f_gpen : Inf< double >();
  else
   if( mx && clash( n , v_Goal ) )
    sinkc[ n ] = Inf< double >();
  }
 }  // end( PlanningBlock::group_transitions )

/*--------------------------------------------------------------------------*/

namespace {

/// the coarsest bisimulation of the graph of the transitions trans of each
/// operator, the nodes being first split by the cost sinkc of their arc
/// into the sink: the class of each node, and their number in K. The
/// classes are refined by the signature of each node, its class and the
/// set of the pairs of an operator and the class of its successor, until
/// no class splits (Kanellakis and Smolka, Inf. Comput. 1990)

using Arcs = std::vector< std::pair< Block::Index , Block::Index > >;

std::vector< Block::Index > bisimulation( const std::vector< Arcs > & trans ,
					  const std::vector< double > & sinkc ,
					  Block::Index & K )
{
 using Index = Block::Index;
 const Index N = sinkc.size();

 // the successors of each node, by operator
 std::vector< std::vector< std::pair< Index , Index > > > out( N );
 for( Index o = 0 ; o < trans.size() ; ++o )
  for( const auto & [ n , m ] : trans[ o ] )
   out[ n ].emplace_back( o , m );

 std::vector< Index > cls( N );
 {
  std::map< double , Index > id;
  for( Index n = 0 ; n < N ; ++n )
   cls[ n ] = id.try_emplace( sinkc[ n ] , id.size() ).first->second;
  K = id.size();
  }

 std::vector< Index > sig;
 std::vector< std::pair< Index , Index > > succ;
 for( ;; ) {
  std::map< std::vector< Index > , Index > id;
  std::vector< Index > nc( N );
  for( Index n = 0 ; n < N ; ++n ) {
   succ.clear();
   for( const auto & [ o , m ] : out[ n ] )
    succ.emplace_back( o , cls[ m ] );
   std::sort( succ.begin() , succ.end() );
   succ.erase( std::unique( succ.begin() , succ.end() ) , succ.end() );
   sig.assign( 1 , cls[ n ] );
   for( const auto & [ o , c ] : succ ) {
    sig.push_back( o );
    sig.push_back( c );
    }
   nc[ n ] = id.try_emplace( sig , id.size() ).first->second;
   }
  const Index nk = id.size();
  cls = std::move( nc );
  if( nk == K )
   break;
  K = nk;
  }
 return( cls );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

MCFBlock * PlanningBlock::build_group_flow( Index i )
{
 std::vector< Trans > trans;
 std::vector< bool > leo;
 std::vector< double > sinkc;
 group_transitions( v_fvars[ i ] , trans , leo , sinkc );

 // the nodes: the assignments, or with the shrinking their classes, an
 // arc of o between two classes once and one inside a class making the
 // row of o a <= one
 Index N = sinkc.size();
 if( f_bisim ) {
  Index K = 0;
  auto cls = bisimulation( trans , sinkc , K );
  std::vector< double > csink( K );
  for( Index n = 0 ; n < N ; ++n )
   csink[ cls[ n ] ] = sinkc[ n ];
  for( Index o = 0 ; o < trans.size() ; ++o ) {
   Trans t;
   for( const auto & [ n , m ] : trans[ o ] )
    if( cls[ n ] == cls[ m ] )
     leo[ o ] = true;
    else
     t.emplace_back( cls[ n ] , cls[ m ] );
   std::sort( t.begin() , t.end() );
   t.erase( std::unique( t.begin() , t.end() ) , t.end() );
   trans[ o ] = std::move( t );
   }
  sinkc = std::move( csink );
  v_class[ i ] = std::move( cls );
  N = K;
  }
 v_nnodes[ i ] = N;
 const Index tau = N;  // the sink, 0-based
 Subset Sn , En;
 MCFBlock::Vec_FNumber U;
 MCFBlock::Vec_CNumber C;

 // the labels: the operators with the same transitions and the same kind of
 // row, if they are combined, else one per operator, in the order of their
 // first operator
 std::vector< std::vector< Index > > labels;
 std::map< std::pair< Trans , bool > , Index > lab_of;
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  if( trans[ o ].empty() )
   continue;
  if( f_lcomb ) {
   auto [ it , fresh ] = lab_of.emplace( std::make_pair( trans[ o ] ,
							 bool( leo[ o ] ) ) ,
					 labels.size() );
   if( ! fresh ) {
    labels[ it->second ].push_back( o );
    continue;
    }
   }
  labels.push_back( { o } );
  }

 // the arcs of each label, with the sum of the bounds of its operators as
 // capacity, closed if none of them is available
 for( Index l = 0 ; l < labels.size() ; ++l ) {
  const auto & L = labels[ l ];
  double cap = 0;
  bool avail = false;
  for( auto o : L ) {
   cap += count_bound( o );
   avail = avail || v_Avail[ o ];
   }
  std::vector< Index > arcs;
  for( const auto & [ n , m ] : trans[ L.front() ] ) {
   arcs.push_back( Sn.size() );
   Sn.push_back( n + 1 );
   En.push_back( m + 1 );
   U.push_back( cap );
   C.push_back( avail ? 0 : Inf< double >() );
   }
  for( auto o : L ) {
   v_arcs[ o ].emplace_back( i , arcs );
   v_le[ o ].push_back( leo[ o ] );
   v_labof[ o ].push_back( l );
   }
  }
 v_lab[ i ] = std::move( labels );

 // the arcs into the sink, one from each node, those from the nodes that
 // do not agree with the goal closed [see group_transitions()]
 v_sink[ i ] = Sn.size();
 for( Index n = 0 ; n < N ; ++n ) {
  Sn.push_back( n + 1 );
  En.push_back( tau + 1 );
  U.push_back( Inf< double >() );
  C.push_back( sinkc[ n ] );
  }

 MCFBlock::Vec_FNumber B( N + 1 , 0 );
 B[ node_of( i , v_Init ) ] = -1;
 B[ tau ] = 1;

 auto mcf = new MCFBlock( this );
 mcf->load( N + 1 , Sn.size() , En , Sn , U , C , B );
 return( mcf );

 }  // end( PlanningBlock::build_group_flow )

/*--------------------------------------------------------------------------*/

Block::Index PlanningBlock::group_node( const std::vector< Index > & P ,
					const std::vector< Index > & s ) const
{
 Index n = 0 , r = 1;
 for( auto v : P ) {
  n += s[ v ] * r;
  r *= v_Domain[ v ];
  }
 return( n );

 }  // end( PlanningBlock::group_node )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< Block::Index > >
PlanningBlock::pair_candidates( void ) const
{
 // the default groups of at least two variables that are not factors, each
 // once, with at most 1e6 assignments as the factors
 std::set< std::vector< Index > > seen;
 for( const auto & f : v_fvars ) {
  auto g = f;
  std::sort( g.begin() , g.end() );
  seen.insert( std::move( g ) );
  }
 std::vector< std::vector< Index > > out;
 auto groups = v_groups_set.empty() ? default_groups() : v_groups_set;
 for( auto g : primary_groups( std::move( groups ) ) ) {
  if( g.size() < 2 )
   continue;
  double n = 1;
  for( auto v : g )
   n *= v_Domain[ v ];
  if( n > 1e6 )
   continue;
  std::sort( g.begin() , g.end() );
  if( seen.insert( g ).second )
   out.push_back( std::move( g ) );
  }
 return( out );

 }  // end( PlanningBlock::pair_candidates )

/*--------------------------------------------------------------------------*/

void PlanningBlock::pair_distances( PairRow & row ) const
{
 std::vector< Trans > trans;
 std::vector< bool > leo;
 std::vector< double > sinkc;
 group_transitions( row.f_vars , trans , leo , sinkc );
 const Index N = sinkc.size();

 // the arcs into each node, with their cost under c', 0 for the operators
 // with no coefficient
 std::vector< double > cost( get_NOps() , 0 );
 for( const auto & [ o , c ] : row.f_coef )
  cost[ o ] = c;
 std::vector< std::vector< std::pair< Index , double > > > in( N );
 for( Index o = 0 ; o < trans.size() ; ++o )
  for( const auto & [ n , m ] : trans[ o ] )
   in[ m ].emplace_back( n , cost[ o ] );

 // Bellman-Ford from the sink by a queue of the nodes whose distance has
 // decreased; a node entering it more than N times would be on a cycle of
 // negative cost, which a row separated at feasible potentials does not
 // have: if it happens all the same, the row is made redundant
 auto & d = row.f_dist;
 d.assign( N , Inf< double >() );
 std::vector< Index > queue , times( N , 0 );
 std::vector< char > inq( N , 0 );
 for( Index n = 0 ; n < N ; ++n )
  if( sinkc[ n ] == 0 ) {
   d[ n ] = 0;
   queue.push_back( n );
   inq[ n ] = 1;
   }
 for( Index h = 0 ; h < queue.size() ; ++h ) {
  const Index m = queue[ h ];
  inq[ m ] = 0;
  for( const auto & [ n , c ] : in[ m ] )
   if( d[ m ] + c < d[ n ] - 1e-12 ) {
    d[ n ] = d[ m ] + c;
    if( inq[ n ] )
     continue;
    if( ++times[ n ] > N ) {
     d.assign( N , -Inf< double >() );
     return;
     }
    queue.push_back( n );
    inq[ n ] = 1;
    }
  }
 }  // end( PlanningBlock::pair_distances )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::separate_pair_row( const std::vector< Index > & P ,
				       const std::vector< double > & Y ,
				       BlockSolverConfig * bsc ,
				       PairRow & row ) const
{
 static const std::string _prfx =
                         "PlanningBlock::generate_dynamic_constraints: ";

 std::vector< Trans > trans;
 std::vector< bool > leo;
 std::vector< double > sinkc;
 group_transitions( P , trans , leo , sinkc );
 const Index N = sinkc.size();
 const Index n0 = group_node( P , v_Init );

 // the operators with arcs in the graph of P, the others having none
 std::vector< Index > ops;
 Index na = 0;
 for( Index o = 0 ; o < trans.size() ; ++o )
  if( ! trans[ o ].empty() ) {
   ops.push_back( o );
   na += trans[ o ].size();
   }
 if( ops.empty() )
  return( false );

 // the linear program of the separation: phi_n, then c'_o, with the rows
 // phi_n - phi_m - c'_o <= 0 of the arcs and the bounds of the Variable;
 // the containers outlive the AbstractBlock, which does not delete them
 std::vector< ColVariable > phi( N ) , cv( ops.size() );
 std::vector< FRowConstraint > rows( na );
 std::vector< BoxConstraint > box( N + ops.size() );
 FRealObjective obj;
 auto blk = new AbstractBlock();
 BlockSolverConfig * cbsc = nullptr;
 const auto cleanup = [ & ]() {
  if( cbsc ) {
   cbsc->clear();
   cbsc->apply( blk );
   delete cbsc;
   }
  delete blk;
  };

 bool found = false;
 try {
  blk->add_static_variable( phi , "phi" );
  blk->add_static_variable( cv , "c" );
  Index r = 0;
  for( Index k = 0 ; k < ops.size() ; ++k )
   for( const auto & [ n , m ] : trans[ ops[ k ] ] ) {
    LinearFunction::v_coeff_pair coeffs = {
     { & phi[ n ] , 1.0 } , { & phi[ m ] , -1.0 } , { & cv[ k ] , -1.0 } };
    rows[ r ].set_rhs( 0 , eNoMod );
    rows[ r ].set_lhs( -Inf< double >() , eNoMod );
    rows[ r++ ].set_function( new LinearFunction( std::move( coeffs ) ) ,
			      eNoMod );
    }
  blk->add_static_constraint( rows , "Arc" );
  const double big = double( N ) + 1;
  for( Index n = 0 ; n < N ; ++n ) {
   box[ n ].set_variable( & phi[ n ] , eNoMod );
   box[ n ].set_lhs( - big , eNoMod );
   box[ n ].set_rhs( sinkc[ n ] == 0 ? 0 : big , eNoMod );
   }
  for( Index k = 0 ; k < ops.size() ; ++k ) {
   auto & b = box[ N + k ];
   b.set_variable( & cv[ k ] , eNoMod );
   b.set_lhs( leo[ ops[ k ] ] ? 0 : -1 , eNoMod );
   b.set_rhs( 1 , eNoMod );
   }
  blk->add_static_constraint( box , "Bounds" );

  LinearFunction::v_coeff_pair coeffs = { { & phi[ n0 ] , 1.0 } };
  for( Index k = 0 ; k < ops.size() ; ++k )
   if( Y[ ops[ k ] ] != 0 )
    coeffs.emplace_back( & cv[ k ] , - Y[ ops[ k ] ] );
  obj.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
  obj.set_sense( Objective::eMax , eNoMod );
  blk->set_objective( & obj , eNoMod );

  cbsc = bsc->clone();
  cbsc->apply( blk );
  if( blk->get_registered_solvers().empty() )
   throw( std::logic_error( _prfx + "the BlockSolverConfig of the "
			    "separation registers no Solver" ) );
  auto solver = blk->get_registered_solvers().front();
  const int status = solver->compute();
  if( ( status != Solver::kOK ) && ( status != Solver::kLowPrecision ) )
   throw( std::logic_error( _prfx + "the Solver of the separation ends "
			    "with status " + std::to_string( status ) ) );
  solver->get_var_solution();

  // the coefficients, those of the operators that may leave the node as
  // it is not negative; the exact distances under them, and the violation
  row.f_vars = P;
  row.f_coef.clear();
  for( Index k = 0 ; k < ops.size() ; ++k ) {
   double c = cv[ k ].get_value();
   if( leo[ ops[ k ] ] )
    c = std::max( c , 0.0 );
   if( std::abs( c ) > 1e-9 )
    row.f_coef.emplace_back( ops[ k ] , c );
   }
  pair_distances( row );
  double lhs = 0;
  for( const auto & [ o , c ] : row.f_coef )
   lhs += c * Y[ o ];
  found = ( row.f_dist[ n0 ] - lhs > f_peps );
  }
 catch( ... ) {
  cleanup();
  throw;
  }

 cleanup();
 return( found );

 }  // end( PlanningBlock::separate_pair_row )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_dynamic_constraints( Configuration * dycc )
{
 static const std::string _prfx =
                         "PlanningBlock::generate_dynamic_constraints: ";

 Block::generate_dynamic_constraints();  // these of the sub-Block

 if( ( ! f_pairs ) || ( ! f_YB ) || is_timed() ||
     ( f_structure == kStar ) || ( ! ( AR & HasCns ) ) )
  return;
 if( f_gpen > 0 )
  throw( std::logic_error( _prfx + "the pair rows need a hard goal" ) );

 auto bsc = dynamic_cast< BlockSolverConfig * >( dycc );
 if( ( ! bsc ) && f_BlockConfig )
  bsc = dynamic_cast< BlockSolverConfig * >(
		       f_BlockConfig->f_dynamic_constraints_Configuration );
 if( ! bsc )
  throw( std::logic_error( _prfx + "the separation of the pair rows needs "
			   "a BlockSolverConfig" ) );

 const auto Y = get_counts();
 std::list< FRowConstraint > rows;
 for( const auto & P : pair_candidates() ) {
  PairRow r;
  if( ! separate_pair_row( P , Y , bsc , r ) )
   continue;
  LinearFunction::v_coeff_pair coeffs;
  coeffs.reserve( r.f_coef.size() );
  for( const auto & [ o , c ] : r.f_coef )
   coeffs.emplace_back( v_x[ o ] , c );
  auto & row = rows.emplace_back();
  row.set_rhs( Inf< double >() , eNoMod );
  row.set_lhs( pair_lhs( r ) , eNoMod );
  row.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
  v_pptr.push_back( & row );
  v_pcut.push_back( std::move( r ) );
  }
 if( ! rows.empty() )
  f_YB->add_dynamic_constraints( v_prow , rows );

 }  // end( PlanningBlock::generate_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void PlanningBlock::update_pair_rows( ModParam issueAMod )
{
 for( Index k = 0 ; k < v_pcut.size() ; ++k )
  if( const double r = pair_lhs( v_pcut[ k ] ) ;
      r != v_pptr[ k ]->get_lhs() )
   v_pptr[ k ]->set_lhs( r , issueAMod );

 }  // end( PlanningBlock::update_pair_rows )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< Block::Index > >
PlanningBlock::get_pair_groups( void ) const
{
 std::vector< std::vector< Index > > out;
 out.reserve( v_pcut.size() );
 for( const auto & r : v_pcut )
  out.push_back( r.f_vars );
 return( out );
 }

/*--------------------------------------------------------------------------*/

MCFBlock * PlanningBlock::build_time_flow( Index i )
{
 const Index v = v_fvars[ i ].front();
 const Index D = v_Domain[ v ];
 const Index T = f_horizon;
 const Index tau = ( T + 1 ) * D;  // the sink, 0-based
 const auto node = [ D ]( Index d , Index t ) { return( t * D + d + 1 ); };

 // the arcs of step 0: these of the operators, then these keeping the
 // values; the other steps repeat them, shifted
 std::vector< std::pair< Index , Index > > arc0;  // ( from , to ) values
 std::vector< double > cst0;
 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  const auto & op = v_Ops[ o ];
  for( const auto & e : op.f_effect ) {
   if( ( e.f_var != v ) || ( e.f_pre == int( e.f_post ) ) )
    continue;  // not on v, or a prevail condition
   // with any value before, the arcs come from every value, the one it
   // sets included (from which o leaves v as it is)
   std::vector< Index > arcs;
   for( Index d = 0 ; d < D ; ++d )
    if( ( e.f_pre < 0 ) || ( d == Index( e.f_pre ) ) ) {
     arcs.push_back( arc0.size() );
     arc0.emplace_back( d , e.f_post );
     cst0.push_back( v_Avail[ o ] ? 0 : Inf< double >() );
     }
   v_arcs[ o ].emplace_back( i , std::move( arcs ) );
   v_le[ o ].push_back( false );
   }
  }
 v_keep[ i ].resize( D );
 for( Index d = 0 ; d < D ; ++d ) {
  v_keep[ i ][ d ] = arc0.size();
  arc0.emplace_back( d , d );
  cst0.push_back( 0 );
  }
 v_step_arcs[ i ] = arc0.size();

 Subset Sn , En;
 MCFBlock::Vec_FNumber U;
 MCFBlock::Vec_CNumber C;
 for( Index t = 0 ; t < T ; ++t )
  for( Index a = 0 ; a < arc0.size() ; ++a ) {
   Sn.push_back( node( arc0[ a ].first , t ) );
   En.push_back( node( arc0[ a ].second , t + 1 ) );
   U.push_back( 1 );
   C.push_back( cst0[ a ] );
   }

 // the arcs into the sink from step T, one from each value, those from
 // the values other than the goal one closed
 v_sink[ i ] = Sn.size();
 for( Index d = 0 ; d < D ; ++d ) {
  Sn.push_back( node( d , T ) );
  En.push_back( tau + 1 );
  U.push_back( 1 );
  C.push_back( goal_cost( i , d ) );
  }

 // the state from a source, the node after the sink, by an arc to each
 // value at step 0
 if( f_source ) {
  v_src[ i ] = Sn.size();
  for( Index d = 0 ; d < D ; ++d ) {
   Sn.push_back( tau + 2 );
   En.push_back( node( d , 0 ) );
   U.push_back( 1 );
   C.push_back( 0 );
   }
  }

 MCFBlock::Vec_FNumber B( f_source ? tau + 2 : tau + 1 , 0 );
 B[ f_source ? tau + 1 : node( v_Init[ v ] , 0 ) - 1 ] = -1;
 B[ tau ] = 1;

 auto mcf = new MCFBlock( this );
 mcf->load( B.size() , Sn.size() , En , Sn , U , C , B );
 return( mcf );

 }  // end( PlanningBlock::build_time_flow )

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningBlock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
