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

#include "LinearFunction.h"

#include <algorithm>

#include <cmath>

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
			  std::vector< Operator > && Ops )
{
 static const std::string _prfx = "PlanningBlock::load: ";

 guts_of_destructor();  // discard the previous instance, if any

 v_Domain = std::move( Domain );
 v_Init = std::move( Init );
 v_Goal = std::move( Goal );
 v_Ops = std::move( Ops );
 v_Avail.assign( v_Ops.size() , true );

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
 for( auto & dv : Domain ) {
  in.expect( "begin_variable" );
  in.line( "the name of a variable" );
  if( in.one( "the axiom layer" ) != -1 )
   throw( std::invalid_argument( _prfx + "axioms are not supported" ) );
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
   std::istringstream is( in.line( "an effect" ) );
   long nc , v , pre , post;
   if( ! ( is >> nc ) )
    throw( std::invalid_argument( _prfx + "error reading an effect" ) );
   if( nc != 0 )
    throw( std::invalid_argument( _prfx + "conditional effects are not "
				  "supported" ) );
   if( ! ( is >> v >> pre >> post ) )
    throw( std::invalid_argument( _prfx + "error reading an effect" ) );
   if( ( v < 0 ) || ( pre < -1 ) || ( post < 0 ) )
    throw( std::invalid_argument( _prfx + "wrong effect" ) );
   e = { Index( v ) , int( pre ) , Index( post ) };
   }
  const auto c = in.one( "the cost of an operator" );
  op.f_cost = metric ? double( c ) : 1;
  in.expect( "end_operator" );
  }

 if( in.one( "the number of axioms" ) != 0 )
  throw( std::invalid_argument( _prfx + "axioms are not supported" ) );

 load( std::move( Domain ) , std::move( Init ) , std::move( Goal ) ,
       std::move( Ops ) );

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
  for( Index i = e0 ; i < e1 ; ++i )
   op.f_effect.push_back( { Index( evar[ i ] ) , epre[ i ] ,
			    Index( epost[ i ] ) } );
  v_Avail[ o ] = avail[ o ];
  }

 check_data( _prfx );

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

 if( ( st != kNoStructure ) && ( st != kStatic ) && ( st != kTimeExpanded ) )
  throw( std::invalid_argument( _prfx + "unknown structure " +
				std::to_string( st ) ) );

 Index T = 0;
 if( st == kTimeExpanded ) {
  if( val < 1 )
   throw( std::invalid_argument( _prfx + "kTimeExpanded needs a positive "
				 "horizon" ) );
  T = Index( val );
  }
 const double bound = ( st == kStatic ) && ( val > 0 ) ? val : 0;

 if( ( st == f_structure ) && ( T == f_horizon ) && ( bound == f_bound ) &&
     ( ( st == kNoStructure ) || ( ! v_Block.empty() ) ) )
  return;  // the structure is the one asked for

 if( AR & HasVar )
  throw( std::logic_error( _prfx + "the abstract representation has been "
			   "generated already, hence the structure can no "
			   "longer be changed" ) );

 clear_structure();
 f_structure = st;
 f_horizon = T;
 f_bound = bound;
 if( f_structure != kNoStructure )
  build_structure();

 }  // end( PlanningBlock::set_structure )

/*--------------------------------------------------------------------------*/

void PlanningBlock::generate_abstract_variables( Configuration * stvv )
{
 if( AR & HasVar )  // the Variable are there already
  return;           // nothing to do

 if( ( f_structure != kNoStructure ) && v_Block.empty() )
  build_structure();

 // the continuous relaxation, if the Configuration asks for it
 auto c = dynamic_cast< SimpleConfiguration< int > * >( stvv );
 if( ( ! c ) && f_BlockConfig )
  c = dynamic_cast< SimpleConfiguration< int > * >(
                        f_BlockConfig->f_static_variables_Configuration );
 if( c && ( c->value() == 1 ) && v_Y )
  for( auto & y : *v_Y )
   y.set_type( ColVariable::kNonNegative , eNoMod );

 Block::generate_abstract_variables();  // these of the sub-Block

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

 const Index no = get_NOps();
 const Index T = ( f_structure == kTimeExpanded ) ? f_horizon : 1;

 // the coefficients of the rows, and whether each linking one is <=
 std::vector< std::pair< LinearFunction::v_coeff_pair , bool > > link;
 std::vector< LinearFunction::v_coeff_pair > prv;

 for( Index t = 0 ; t < T ; ++t )
  for( Index o = 0 ; o < no ; ++o ) {
   auto y = & ( *v_Y )[ o + t * no ];

   // sum of the flows on the arcs of o in the graph of v, minus y: = 0, or
   // <= 0 with kStatic if o sets v whatever its value [see build_*_flow()]
   for( Index i = 0 ; i < v_arcs[ o ].size() ; ++i ) {
    const auto & [ v , arcs ] = v_arcs[ o ][ i ];
    auto mcf = get_flow( v );
    const Index off = ( f_structure == kTimeExpanded ) ?
                      t * v_step_arcs[ v ] : 0;
    LinearFunction::v_coeff_pair coeffs;
    coeffs.reserve( arcs.size() + 1 );
    for( auto a : arcs )
     coeffs.emplace_back( mcf->i2p_x( a + off ) , 1.0 );
    coeffs.emplace_back( y , -1.0 );
    link.emplace_back( std::move( coeffs ) ,
		       v_any[ o ][ i ] && ( f_structure == kStatic ) );
    }

   if( f_structure != kTimeExpanded )
    continue;

   // x_{o,t} <= the flow keeping w at d from t to t + 1, for each prevail
   // condition ( w , d ) of o, including the effects that change nothing
   const auto prevail = [ & ]( Index w , Index d ) {
    auto mcf = get_flow( w );
    LinearFunction::v_coeff_pair coeffs( 2 );
    coeffs[ 0 ] = { y , 1.0 };
    coeffs[ 1 ] = { mcf->i2p_x( v_keep[ w ][ d ] + t * v_step_arcs[ w ] ) ,
		    -1.0 };
    prv.push_back( std::move( coeffs ) );
    };

   for( const auto & [ w , d ] : v_Ops[ o ].f_prevail )
    prevail( w , d );
   for( const auto & e : v_Ops[ o ].f_effect )
    if( e.f_pre == int( e.f_post ) )
     prevail( e.f_var , e.f_post );
   }

 v_link.resize( link.size() );
 for( Index i = 0 ; i < link.size() ; ++i ) {
  v_link[ i ].set_lhs( link[ i ].second ? -Inf< double >() : 0 , eNoMod );
  v_link[ i ].set_rhs( 0 , eNoMod );
  v_link[ i ].set_function( new LinearFunction(
				     std::move( link[ i ].first ) ) , eNoMod );
  }
 add_static_constraint( v_link , "Link" );

 v_prevail.resize( prv.size() );
 for( Index i = 0 ; i < prv.size() ; ++i ) {
  v_prevail[ i ].set_lhs( -Inf< double >() , eNoMod );
  v_prevail[ i ].set_rhs( 0 , eNoMod );
  v_prevail[ i ].set_function( new LinearFunction( std::move( prv[ i ] ) ) ,
			       eNoMod );
  }
 if( ! v_prevail.empty() )
  add_static_constraint( v_prevail , "Prevail" );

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
 if( ( f_structure == kNoStructure ) || ( ! v_Y ) )
  throw( std::logic_error( "PlanningBlock::get_counts: no structure or no "
			   "Variable" ) );

 const Index no = get_NOps();
 std::vector< double > cnt( no , 0 );
 for( Index i = 0 ; i < v_Y->size() ; ++i )
  cnt[ i % no ] += ( *v_Y )[ i ].get_value();
 return( cnt );

 }  // end( PlanningBlock::get_counts )

/*--------------------------------------------------------------------------*/

std::vector< Block::Index > PlanningBlock::get_plan( void ) const
{
 if( ( f_structure != kTimeExpanded ) || ( ! v_Y ) )
  throw( std::logic_error( "PlanningBlock::get_plan: the structure is not "
			   "kTimeExpanded or there are no Variable" ) );

 const Index no = get_NOps();
 std::vector< Index > plan;
 for( Index t = 0 ; t < f_horizon ; ++t )
  for( Index o = 0 ; o < no ; ++o )
   if( ( *v_Y )[ o + t * no ].get_value() >= 0.5 )
    plan.push_back( o );
 return( plan );

 }  // end( PlanningBlock::get_plan )

/*--------------------------------------------------------------------------*/

bool PlanningBlock::is_plan( const std::vector< Index > & plan ,
			     double * cost ) const
{
 auto s = v_Init;
 double c = 0;
 for( auto o : plan ) {
  if( ( o >= get_NOps() ) || ( ! v_Avail[ o ] ) )
   return( false );
  const auto & op = v_Ops[ o ];
  for( const auto & [ w , d ] : op.f_prevail )
   if( s[ w ] != d )
    return( false );
  for( const auto & e : op.f_effect )
   if( ( e.f_pre >= 0 ) && ( s[ e.f_var ] != Index( e.f_pre ) ) )
    return( false );
  for( const auto & e : op.f_effect )
   s[ e.f_var ] = e.f_post;
  c += op.f_cost;
  }

 for( const auto & [ v , d ] : v_Goal )
  if( s[ v ] != d )
   return( false );

 if( cost )
  *cost = c;
 return( true );

 }  // end( PlanningBlock::is_plan )

/*--------------------------------------------------------------------------*/

void PlanningBlock::set_plan_solution( const std::vector< Index > & plan )
{
 static const std::string _prfx = "PlanningBlock::set_plan_solution: ";

 if( ( f_structure == kNoStructure ) || ( ! v_Y ) )
  throw( std::logic_error( _prfx + "no structure or no Variable" ) );
 if( ! is_plan( plan ) )
  throw( std::invalid_argument( _prfx + "not a plan" ) );
 if( ( f_structure == kTimeExpanded ) && ( plan.size() > f_horizon ) )
  throw( std::invalid_argument( _prfx + "the plan is longer than the "
				"horizon" ) );

 const Index nv = get_NVars();
 const Index no = get_NOps();
 const bool tx = ( f_structure == kTimeExpanded );

 std::vector< double > y( v_Y->size() , 0 );
 std::vector< std::vector< double > > f( nv );
 for( Index v = 0 ; v < nv ; ++v )
  f[ v ].assign( get_flow( v )->get_NArcs() , 0 );

 auto s = v_Init;
 const Index T = tx ? f_horizon : plan.size();
 for( Index t = 0 ; t < T ; ++t ) {
  std::vector< bool > moved( nv , false );
  if( t < plan.size() ) {
   const Index o = plan[ t ];
   y[ tx ? o + t * no : o ] += 1;
   for( Index i = 0 ; i < v_arcs[ o ].size() ; ++i ) {
    const auto & [ v , arcs ] = v_arcs[ o ][ i ];
    Index post = 0;
    for( const auto & e : v_Ops[ o ].f_effect )
     if( e.f_var == v )
      post = e.f_post;
    const Index cur = s[ v ];
    if( tx ) {
     f[ v ][ arcs[ v_any[ o ][ i ] ? cur : 0 ] + t * v_step_arcs[ v ] ] = 1;
     moved[ v ] = true;
     }
    else
     if( ! v_any[ o ][ i ] )
      f[ v ][ arcs[ 0 ] ] += 1;
     else
      if( cur != post )
       f[ v ][ arcs[ cur < post ? cur : cur - 1 ] ] += 1;
    }
   for( const auto & e : v_Ops[ o ].f_effect )
    s[ e.f_var ] = e.f_post;
   }
  if( tx )  // the other variables keep their value
   for( Index v = 0 ; v < nv ; ++v )
    if( ! moved[ v ] )
     f[ v ][ v_keep[ v ][ s[ v ] ] + t * v_step_arcs[ v ] ] = 1;
  }

 // the arcs into the sinks, from the final values
 for( Index v = 0 ; v < nv ; ++v )
  f[ v ][ v_sink[ v ] + s[ v ] ] = 1;

 for( Index i = 0 ; i < y.size() ; ++i )
  ( *v_Y )[ i ].set_value( y[ i ] );
 for( Index v = 0 ; v < nv ; ++v ) {
  auto mcf = get_flow( v );
  for( Index a = 0 ; a < f[ v ].size() ; ++a )
   mcf->i2p_x( a )->set_value( f[ v ][ a ] );
  }
 }  // end( PlanningBlock::set_plan_solution )

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR CHANGING THE DATA -------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_init( Subset && vars ,
			      const std::vector< Index > & vals ,
			      ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "PlanningBlock::chg_init: ";

 if( vals.size() < vars.size() )
  throw( std::invalid_argument( _prfx + "fewer values than variables" ) );

 // the variables whose initial value changes, with the new one
 Subset chg;
 std::vector< Index > val;
 for( Index i = 0 ; i < vars.size() ; ++i ) {
  const auto v = vars[ i ];
  if( ( v >= get_NVars() ) || ( vals[ i ] >= v_Domain[ v ] ) )
   throw( std::invalid_argument( _prfx + "wrong value of variable " +
				 std::to_string( v ) ) );
  if( v_Init[ v ] != vals[ i ] ) {
   chg.push_back( v );
   val.push_back( vals[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) )
  for( Index i = 0 ; i < chg.size() ; ++i ) {
   const auto v = chg[ i ];
   const auto old = v_Init[ v ];
   v_Init[ v ] = val[ i ];
   // the unit of supply moves from the old value to the new one, whose
   // nodes are the first ones in both structures (those of step 0)
   if( f_YB ) {
    const std::vector< double > dfct = { 0 , -1 };
    get_flow( v )->chg_dfcts( dfct , Subset{ old , val[ i ] } , false ,
			      issueMod , issueAMod );
    }
   }

 if( issue_pmod( issueMod , PlanningBlockMod::changes_of(
                 PlanningBlockMod::eChgInit ) ) )
  add_Modification( std::make_shared< PlanningBlockMod >( this ,
			     PlanningBlockMod::eChgInit , std::move( chg ) ) ,
		    Observer::par2chnl( issueMod ) );

 }  // end( PlanningBlock::chg_init )

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_goal( Subset && vars ,
			      const std::vector< int > & vals ,
			      ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "PlanningBlock::chg_goal: ";

 if( vals.size() < vars.size() )
  throw( std::invalid_argument( _prfx + "fewer values than variables" ) );

 // the variables whose goal value changes, with the new one
 Subset chg;
 std::vector< int > val;
 for( Index i = 0 ; i < vars.size() ; ++i ) {
  const auto v = vars[ i ];
  if( ( v >= get_NVars() ) || ( vals[ i ] < -1 ) ||
      ( vals[ i ] >= int( v_Domain[ v ] ) ) )
   throw( std::invalid_argument( _prfx + "wrong value of variable " +
				 std::to_string( v ) ) );
  if( goal_of( v ) != vals[ i ] ) {
   chg.push_back( v );
   val.push_back( vals[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) )
  for( Index i = 0 ; i < chg.size() ; ++i ) {
   const auto v = chg[ i ];
   const int g = val[ i ];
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

   // the arcs into the sink: the one from the goal value open and the
   // others closed, or all open if v is no longer in the goal
   if( f_YB ) {
    Subset opn , cls;
    for( Index d = 0 ; d < v_Domain[ v ] ; ++d )
     ( ( g < 0 ) || ( d == Index( g ) ) ? opn : cls ).push_back(
							   v_sink[ v ] + d );
    if( ! cls.empty() )
     get_flow( v )->close_arcs( std::move( cls ) , true , issueMod ,
				issueAMod );
    get_flow( v )->open_arcs( std::move( opn ) , true , issueMod ,
			      issueAMod );
    }
   }

 if( issue_pmod( issueMod , PlanningBlockMod::changes_of(
                 PlanningBlockMod::eChgGoal ) ) )
  add_Modification( std::make_shared< PlanningBlockMod >( this ,
			     PlanningBlockMod::eChgGoal , std::move( chg ) ) ,
		    Observer::par2chnl( issueMod ) );

 }  // end( PlanningBlock::chg_goal )

/*--------------------------------------------------------------------------*/

void PlanningBlock::chg_costs( MF_dbl_sp NCost , Subset && ops ,
			       ModParam issueMod , ModParam issueAMod )
{
 static const std::string _prfx = "PlanningBlock::chg_costs: ";

 if( NCost.size() < ops.size() )
  throw( std::invalid_argument( _prfx + "fewer costs than operators" ) );
 check_ops( ops , _prfx );

 // the operators whose cost changes, with the new one
 Subset chg;
 std::vector< double > cst;
 for( Index i = 0 ; i < ops.size() ; ++i ) {
  if( ( ! ( NCost[ i ] >= 0 ) ) || ( NCost[ i ] == Inf< double >() ) )
   throw( std::invalid_argument( _prfx + "wrong cost of operator " +
				 std::to_string( ops[ i ] ) ) );
  if( v_Ops[ ops[ i ] ].f_cost != NCost[ i ] ) {
   chg.push_back( ops[ i ] );
   cst.push_back( NCost[ i ] );
   }
  }
 if( chg.empty() )  // nothing changes, avoid issuing the Modification
  return;

 if( not_dry_run( issueMod ) ) {
  for( Index i = 0 ; i < chg.size() ; ++i )
   v_Ops[ chg[ i ] ].f_cost = cst[ i ];

  if( f_YB ) {
   // the coefficients of the Objective, that of x_{o,t} being the
   // ( o + t * NOps )-th
   const Index no = get_NOps();
   const Index T = ( f_structure == kTimeExpanded ) ? f_horizon : 1;
   Subset idx;
   LinearFunction::Vec_FunctionValue coef;
   idx.reserve( chg.size() * T );
   coef.reserve( chg.size() * T );
   for( Index t = 0 ; t < T ; ++t )
    for( Index i = 0 ; i < chg.size() ; ++i ) {
     idx.push_back( chg[ i ] + t * no );
     coef.push_back( cst[ i ] );
     }
   auto lf = static_cast< LinearFunction * >( f_Yobj.get_function() );
   lf->modify_coefficients( std::move( coef ) , std::move( idx ) , false ,
			    un_ModBlock( issueAMod ) );

   // with a bound on the optimal cost, U_o depends on c( o ): the bound
   // on Y_o and the capacities of the arcs of o change with it
   if( ( f_structure == kStatic ) && ( f_bound > 0 ) )
    for( auto o : chg ) {
     const double U = count_bound( o );
     ( *v_UB )[ o ].set_rhs( U , un_ModBlock( issueAMod ) );
     for( const auto & [ v , arcs ] : v_arcs[ o ] ) {
      const std::vector< double > cap( arcs.size() , U );
      get_flow( v )->chg_ucaps( cap , Subset( arcs ) , true , issueMod ,
				issueAMod );
      }
     }
   }
  }

 if( issue_pmod( issueMod , PlanningBlockMod::changes_of(
                 PlanningBlockMod::eChgCost ) ) )
  add_Modification( std::make_shared< PlanningBlockMod >( this ,
			     PlanningBlockMod::eChgCost , std::move( chg ) ) ,
		    Observer::par2chnl( issueMod ) );

 }  // end( PlanningBlock::chg_costs )

/*--------------------------------------------------------------------------*/

void PlanningBlock::open_ops( Subset && ops , ModParam issueMod ,
			      ModParam issueAMod )
{
 set_available( std::move( ops ) , true , issueMod , issueAMod );
 }

/*--------------------------------------------------------------------------*/

void PlanningBlock::close_ops( Subset && ops , ModParam issueMod ,
			       ModParam issueAMod )
{
 set_available( std::move( ops ) , false , issueMod , issueAMod );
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

 return( check( & v_link ) && check( & v_prevail ) && check( v_step ) &&
	 check( v_UB ) );

 }  // end( PlanningBlock::is_feasible )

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
 std::vector< int > pvar , pval , evar , epre , epost;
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
 put_vector( group , "PrevailStart" , netCDF::NcInt() , dop , pst );
 put_vector( group , "EffectStart" , netCDF::NcInt() , dop , est );
 put_vector( group , "PrevailVar" , netCDF::NcInt() , dp , pvar );
 put_vector( group , "PrevailVal" , netCDF::NcInt() , dp , pval );
 put_vector( group , "EffectVar" , netCDF::NcInt() , de , evar );
 put_vector( group , "EffectPre" , netCDF::NcInt() , de , epre );
 put_vector( group , "EffectPost" , netCDF::NcInt() , de , epost );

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
  for( const auto & e : op.f_effect )
   output << " " << e.f_var << ":" << e.f_pre << "->" << e.f_post;
  output << std::endl;
  }
 }  // end( PlanningBlock::print )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void PlanningBlock::clear_structure( void )
{
 // the Function of the linking Constraint and of the Objective of the
 // AbstractBlock are emptied before the sub-Block, whose Variable they
 // use, are deleted
 Constraint::clear( v_link );
 Constraint::clear( v_prevail );
 reset_static_constraints();
 f_Yobj.clear();

 reset_nested_Block();  // the AbstractBlock deletes its Variable and rows
 f_YB = nullptr;
 v_Y = nullptr;
 v_UB = nullptr;
 v_step = nullptr;
 f_Yobj.set_function( nullptr , eNoMod );

 v_link.clear();
 v_prevail.clear();
 v_arcs.clear();
 v_any.clear();
 v_step_arcs.clear();
 v_keep.clear();
 v_sink.clear();
 AR = 0;

 }  // end( PlanningBlock::clear_structure )

/*--------------------------------------------------------------------------*/

void PlanningBlock::guts_of_destructor( void )
{
 clear_structure();
 f_structure = kNoStructure;
 f_horizon = 0;
 f_bound = 0;

 }  // end( PlanningBlock::guts_of_destructor )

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
   }
  }
 }  // end( PlanningBlock::check_data )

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
 const double c = v_Ops[ o ].f_cost;
 return( ( f_bound > 0 ) && ( c > 0 ) ? std::floor( f_bound / c + 1e-9 )
	                               : num_states() );

 }  // end( PlanningBlock::count_bound )

/*--------------------------------------------------------------------------*/

int PlanningBlock::goal_of( Index v ) const
{
 for( const auto & [ w , d ] : v_Goal )
  if( w == v )
   return( int( d ) );
 return( -1 );

 }  // end( PlanningBlock::goal_of )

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

void PlanningBlock::set_available( Subset && ops , bool avail ,
				   ModParam issueMod , ModParam issueAMod )
{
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
  const Index T = ( f_structure == kTimeExpanded ) ? f_horizon : 1;
  for( auto o : chg ) {
   v_Avail[ o ] = avail;
   if( ! f_YB )  // no sub-Block, the data alone
    continue;

   // the Variable of o fixed to 0, or free again
   for( Index t = 0 ; t < T ; ++t ) {
    auto & y = ( *v_Y )[ o + t * no ];
    if( ! avail )
     y.set_value( 0 );
    y.is_fixed( ! avail , un_ModBlock( issueAMod ) );
    }

   // the arcs of o, at every step with kTimeExpanded, closed or opened
   for( const auto & [ v , arcs ] : v_arcs[ o ] ) {
    const Index sa = ( f_structure == kTimeExpanded ) ? v_step_arcs[ v ]
	                                               : 0;
    Subset a;
    a.reserve( arcs.size() * T );
    for( Index t = 0 ; t < T ; ++t )
     for( auto i : arcs )
      a.push_back( i + t * sa );
    if( avail )
     get_flow( v )->open_arcs( std::move( a ) , true , issueMod , issueAMod );
    else
     get_flow( v )->close_arcs( std::move( a ) , true , issueMod ,
				issueAMod );
    }
   }
  }

 const int type = avail ? PlanningBlockMod::eOpenOps
                        : PlanningBlockMod::eCloseOps;
 if( issue_pmod( issueMod , PlanningBlockMod::changes_of( type ) ) )
  add_Modification( std::make_shared< PlanningBlockMod >( this , type ,
							  std::move( chg ) ) ,
		    Observer::par2chnl( issueMod ) );

 }  // end( PlanningBlock::set_available )

/*--------------------------------------------------------------------------*/

void PlanningBlock::build_structure( void )
{
 const Index nv = get_NVars();
 const Index no = get_NOps();
 const Index T = ( f_structure == kTimeExpanded ) ? f_horizon : 1;

 v_arcs.assign( no , {} );
 v_any.assign( no , {} );
 v_sink.assign( nv , 0 );
 if( f_structure == kTimeExpanded ) {
  v_step_arcs.assign( nv , 0 );
  v_keep.assign( nv , {} );
  }

 for( Index v = 0 ; v < nv ; ++v )
  add_nested_Block( f_structure == kStatic ? build_static_flow( v )
		                           : build_time_flow( v ) );

 // the AbstractBlock of the operators: Y_o, or x_{o,t}
 f_YB = new AbstractBlock( this );
 v_Y = new std::vector< ColVariable >( no * T );
 for( auto & y : *v_Y )
  y.set_type( f_structure == kStatic ? ColVariable::kNatural
		                     : ColVariable::kBinary , eNoMod );
 f_YB->add_static_variable( *v_Y , "x" );

 // the Variable of the disabled operators are fixed to 0
 for( Index t = 0 ; t < T ; ++t )
  for( Index o = 0 ; o < no ; ++o )
   if( ! v_Avail[ o ] ) {
    ( *v_Y )[ o + t * no ].set_value( 0 );
    ( *v_Y )[ o + t * no ].is_fixed( true , eNoMod );
    }

 if( f_structure == kStatic ) {
  // Y_o <= U_o [see the class comments], one per operator so that a new
  // cost changes its own
  v_UB = new std::vector< BoxConstraint >( no );
  for( Index o = 0 ; o < no ; ++o ) {
   ( *v_UB )[ o ].set_variable( & ( *v_Y )[ o ] , eNoMod );
   ( *v_UB )[ o ].set_lhs( 0 , eNoMod );
   ( *v_UB )[ o ].set_rhs( count_bound( o ) , eNoMod );
   }
  f_YB->add_static_constraint( *v_UB , "UB" );
  }
 else {
  // sum_o x_{o,t} <= 1 for each step t
  v_step = new std::vector< FRowConstraint >( T );
  for( Index t = 0 ; t < T ; ++t ) {
   LinearFunction::v_coeff_pair coeffs( no );
   for( Index o = 0 ; o < no ; ++o )
    coeffs[ o ] = { & ( *v_Y )[ o + t * no ] , 1.0 };
   ( *v_step )[ t ].set_lhs( -Inf< double >() , eNoMod );
   ( *v_step )[ t ].set_rhs( 1 , eNoMod );
   ( *v_step )[ t ].set_function( new LinearFunction( std::move( coeffs ) ) ,
				  eNoMod );
   }
  f_YB->add_static_constraint( *v_step , "Step" );
  }

 // the Objective: the costs of the operators, with a coefficient for each
 // Variable, the k-th of v_Y, also when it is 0 so that it can be changed
 LinearFunction::v_coeff_pair coeffs( no * T );
 for( Index t = 0 ; t < T ; ++t )
  for( Index o = 0 ; o < no ; ++o )
   coeffs[ o + t * no ] = { & ( *v_Y )[ o + t * no ] , v_Ops[ o ].f_cost };
 f_Yobj.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
 f_Yobj.set_sense( Objective::eMin , eNoMod );
 f_YB->set_objective( & f_Yobj , eNoMod );

 add_nested_Block( f_YB );

 }  // end( PlanningBlock::build_structure )

/*--------------------------------------------------------------------------*/

MCFBlock * PlanningBlock::build_static_flow( Index v )
{
 const Index D = v_Domain[ v ];
 const Index tau = D;  // the sink, 0-based
 Subset Sn , En;
 MCFBlock::Vec_FNumber U;
 MCFBlock::Vec_CNumber C;

 for( Index o = 0 ; o < get_NOps() ; ++o ) {
  const auto & op = v_Ops[ o ];
  const double cap = count_bound( o );
  const double cst = v_Avail[ o ] ? 0 : Inf< double >();

  for( const auto & e : op.f_effect ) {
   if( ( e.f_var != v ) || ( e.f_pre == int( e.f_post ) ) )
    continue;  // not on v, or a prevail condition
   std::vector< Index > arcs;
   for( Index d = 0 ; d < D ; ++d )
    if( ( d != e.f_post ) && ( ( e.f_pre < 0 ) || ( d == Index( e.f_pre ) ) ) )
     {
     arcs.push_back( Sn.size() );
     Sn.push_back( d + 1 );
     En.push_back( e.f_post + 1 );
     U.push_back( cap );
     C.push_back( cst );
     }
   if( ! arcs.empty() ) {
    v_arcs[ o ].emplace_back( v , std::move( arcs ) );
    // with any value before, o may also leave v as it is: hence the
    // flow on its arcs is at most its count
    v_any[ o ].push_back( e.f_pre < 0 );
    }
   }
  }

 // the arcs into the sink, one from each value, those from the values
 // other than the goal one closed
 v_sink[ v ] = Sn.size();
 const int g = goal_of( v );
 for( Index d = 0 ; d < D ; ++d ) {
  Sn.push_back( d + 1 );
  En.push_back( tau + 1 );
  U.push_back( Inf< double >() );
  C.push_back( ( g < 0 ) || ( d == Index( g ) ) ? 0 : Inf< double >() );
  }

 MCFBlock::Vec_FNumber B( D + 1 , 0 );
 B[ v_Init[ v ] ] = -1;
 B[ tau ] = 1;

 auto mcf = new MCFBlock( this );
 mcf->load( D + 1 , Sn.size() , En , Sn , U , C , B );
 return( mcf );

 }  // end( PlanningBlock::build_static_flow )

/*--------------------------------------------------------------------------*/

MCFBlock * PlanningBlock::build_time_flow( Index v )
{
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
   v_arcs[ o ].emplace_back( v , std::move( arcs ) );
   v_any[ o ].push_back( e.f_pre < 0 );
   }
  }
 v_keep[ v ].resize( D );
 for( Index d = 0 ; d < D ; ++d ) {
  v_keep[ v ][ d ] = arc0.size();
  arc0.emplace_back( d , d );
  cst0.push_back( 0 );
  }
 v_step_arcs[ v ] = arc0.size();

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
 v_sink[ v ] = Sn.size();
 const int g = goal_of( v );
 for( Index d = 0 ; d < D ; ++d ) {
  Sn.push_back( node( d , T ) );
  En.push_back( tau + 1 );
  U.push_back( 1 );
  C.push_back( ( g < 0 ) || ( d == Index( g ) ) ? 0 : Inf< double >() );
  }

 MCFBlock::Vec_FNumber B( tau + 1 , 0 );
 B[ node( v_Init[ v ] , 0 ) - 1 ] = -1;
 B[ tau ] = 1;

 auto mcf = new MCFBlock( this );
 mcf->load( tau + 1 , Sn.size() , En , Sn , U , C , B );
 return( mcf );

 }  // end( PlanningBlock::build_time_flow )

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningBlock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
