/*--------------------------------------------------------------------------*/
/*----------------------- File PlanningLandmarks.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PlanningLMCut class.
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

#include "PlanningLandmarks.h"

#include <algorithm>

#include <functional>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------- AUXILIARY FUNCTIONS --------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the zones of a fact in a round
constexpr char kNone = 0;  ///< in no zone
constexpr char kGoal = 1;  ///< in the goal zone V^*
constexpr char kFront = 2; ///< in V^0, reached from the state

/// builds the compressed lists of \p lists into \p v and \p start
void compress( const std::vector< std::vector< Block::Index > > & lists ,
	       std::vector< Block::Index > & v ,
	       std::vector< Block::Index > & start )
{
 start.assign( lists.size() + 1 , 0 );
 for( Block::Index i = 0 ; i < lists.size() ; ++i )
  start[ i + 1 ] = start[ i ] + lists[ i ].size();
 v.clear();
 v.reserve( start.back() );
 for( const auto & l : lists )
  v.insert( v.end() , l.begin() , l.end() );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF PlanningLMCut -------------------------*/
/*--------------------------------------------------------------------------*/

PlanningLMCut::PlanningLMCut( const PlanningBlock & pb ) : f_pb( pb )
{
 const Index nv = pb.get_NVars();
 f_nops = pb.get_NOps();
 f_no = f_nops + pb.get_axioms().size();

 v_first.assign( nv + 1 , 0 );
 for( Index v = 0 ; v < nv ; ++v )
  v_first[ v + 1 ] = v_first[ v ] + pb.get_Domain( v );
 f_true = v_first[ nv ];
 f_gfact = f_true + 1;
 f_nf = f_true;  // the two artificial facts are not counted

 // the operators, then the axioms; a fact of a derived variable at its
 // default is taken as true, hence left out of the preconditions
 const auto & init = pb.get_Init();
 const auto asked = [ & ]( Index w , Index d ) {
  return( ( ! pb.is_derived( w ) ) || ( d != init[ w ] ) );
  };
 std::vector< std::vector< Index > > pre( f_no ) , add( f_no );
 std::vector< std::vector< Index > > prec( f_gfact + 1 ) ,
                                     ach( f_gfact + 1 );
 for( Index o = 0 ; o < f_no ; ++o ) {
  auto & p = pre[ o ];
  if( o >= f_nops ) {
   const auto & ax = pb.get_axioms()[ o - f_nops ];
   for( const auto & [ w , d ] : ax.f_body )
    if( asked( w , d ) )
     p.push_back( v_first[ w ] + d );
   add[ o ].push_back( v_first[ ax.f_var ] + ax.f_value );
   }
  else {
   const auto & op = pb.get_Op( o );
   for( const auto & [ w , d ] : op.f_prevail )
    if( asked( w , d ) )
     p.push_back( v_first[ w ] + d );
   for( const auto & e : op.f_effect ) {
    if( e.f_pre >= 0 )
     p.push_back( v_first[ e.f_var ] + Index( e.f_pre ) );
    if( e.f_pre != int( e.f_post ) )
     add[ o ].push_back( v_first[ e.f_var ] + e.f_post );
    }
   }
  p.push_back( f_true );
  std::sort( p.begin() , p.end() );
  p.erase( std::unique( p.begin() , p.end() ) , p.end() );
  auto & a = add[ o ];
  std::sort( a.begin() , a.end() );
  a.erase( std::unique( a.begin() , a.end() ) , a.end() );
  for( auto q : p )
   prec[ q ].push_back( o );
  for( auto q : a )
   ach[ q ].push_back( o );
  }

 compress( pre , v_pre , v_pres );
 compress( add , v_add , v_adds );
 compress( prec , v_prec , v_precs );
 compress( ach , v_ach , v_achs );

 v_isgoal.assign( f_gfact + 1 , false );
 v_cost.assign( f_no + 1 , 0 );
 v_h.assign( f_gfact + 1 , 0 );
 v_pcf.assign( f_no + 1 , 0 );
 v_unsat.assign( f_no + 1 , 0 );
 v_mark.assign( f_gfact + 1 , kNone );
 v_incut.assign( f_no + 1 , 0 );

 }  // end( PlanningLMCut::PlanningLMCut )

/*--------------------------------------------------------------------------*/

void PlanningLMCut::push( Index p , double h )
{
 v_heap.emplace_back( h , p );
 std::push_heap( v_heap.begin() , v_heap.end() ,
		 std::greater< std::pair< double , Index > >() );
 }

/*--------------------------------------------------------------------------*/

void PlanningLMCut::reach( Index p )
{
 // the operators of which p is a precondition, and the goal one: p being
 // the last of its preconditions to be reached, it is the pcf, the facts
 // leaving the heap by nondecreasing h^max
 const auto one = [ & ]( Index o ) {
  if( --v_unsat[ o ] )
   return;
  v_pcf[ o ] = p;
  const double val = v_h[ p ] + v_cost[ o ];
  for( auto q = add_begin( o ) ; q != add_end( o ) ; ++q )
   if( val < v_h[ *q ] ) {
    v_h[ *q ] = val;
    push( *q , val );
    }
  };

 for( Index k = v_precs[ p ] ; k < v_precs[ p + 1 ] ; ++k )
  one( v_prec[ k ] );
 if( v_isgoal[ p ] )
  one( f_no );

 }  // end( PlanningLMCut::reach )

/*--------------------------------------------------------------------------*/

void PlanningLMCut::full_hmax( const std::vector< Index > & s )
{
 const Index nv = f_pb.get_NVars();
 std::fill( v_h.begin() , v_h.end() , Inf< double >() );
 for( Index o = 0 ; o < f_no ; ++o )
  v_unsat[ o ] = ( ( o >= f_nops ) || f_pb.get_available( o ) ) ?
                 v_pres[ o + 1 ] - v_pres[ o ] : Inf< Index >();
 v_unsat[ f_no ] = v_goal.size();

 v_heap.clear();
 v_h[ f_true ] = 0;
 push( f_true , 0 );
 for( Index v = 0 ; v < nv ; ++v ) {
  const Index p = v_first[ v ] + s[ v ];
  v_h[ p ] = 0;
  push( p , 0 );
  }

 // an empty goal is reached at once
 if( v_goal.empty() )
  v_h[ f_gfact ] = 0;

 const auto cmp = std::greater< std::pair< double , Index > >();
 while( ! v_heap.empty() ) {
  std::pop_heap( v_heap.begin() , v_heap.end() , cmp );
  const auto [ h , p ] = v_heap.back();
  v_heap.pop_back();
  if( h > v_h[ p ] )  // a stale entry
   continue;
  reach( p );
  }
 }  // end( PlanningLMCut::full_hmax )

/*--------------------------------------------------------------------------*/

void PlanningLMCut::propagate( void )
{
 // the values only decrease, and a fact leaves the heap with its final
 // one; when it is the pcf of an operator, the maximum over the
 // preconditions is recomputed, as another one may now be the largest,
 // possibly with a value still to decrease, which then recomputes it again
 const auto cmp = std::greater< std::pair< double , Index > >();
 const auto one = [ & ]( Index o , Index p ) {
  if( v_unsat[ o ] || ( v_pcf[ o ] != p ) )
   return;
  Index arg = p;
  double mx = v_h[ p ];
  for( auto q = pre_begin( o ) ; q != pre_end( o ) ; ++q )
   if( v_h[ *q ] > mx ) {
    mx = v_h[ *q ];
    arg = *q;
    }
  v_pcf[ o ] = arg;
  const double val = mx + v_cost[ o ];
  for( auto q = add_begin( o ) ; q != add_end( o ) ; ++q )
   if( val < v_h[ *q ] ) {
    v_h[ *q ] = val;
    push( *q , val );
    }
  };

 while( ! v_heap.empty() ) {
  std::pop_heap( v_heap.begin() , v_heap.end() , cmp );
  const auto [ h , p ] = v_heap.back();
  v_heap.pop_back();
  if( h > v_h[ p ] )  // a stale entry
   continue;
  for( Index k = v_precs[ p ] ; k < v_precs[ p + 1 ] ; ++k )
   one( v_prec[ k ] , p );
  if( v_isgoal[ p ] )
   one( f_no , p );
  }
 }  // end( PlanningLMCut::propagate )

/*--------------------------------------------------------------------------*/

double PlanningLMCut::compute( const std::vector< Index > & s ,
			       std::vector< Landmark > * lms )
{
 static const std::string _prfx = "PlanningLMCut::compute: ";

 if( s.size() != f_pb.get_NVars() )
  throw( std::invalid_argument( _prfx + "the state does not have one value "
				"per variable" ) );
 for( Index v = 0 ; v < s.size() ; ++v )
  if( s[ v ] >= f_pb.get_Domain( v ) )
   throw( std::invalid_argument( _prfx + "wrong value of variable " +
				 std::to_string( v ) ) );

 if( lms )
  lms->clear();
 f_rounds = 0;

 // the goal and the costs of now
 for( auto p : v_goal )
  v_isgoal[ p ] = false;
 v_goal.clear();
 for( const auto & [ v , d ] : f_pb.get_Goal() )
  if( ( ! f_pb.is_derived( v ) ) || ( d != f_pb.get_Init()[ v ] ) )
   v_goal.push_back( v_first[ v ] + d );
 std::sort( v_goal.begin() , v_goal.end() );
 v_goal.erase( std::unique( v_goal.begin() , v_goal.end() ) ,
	       v_goal.end() );
 for( auto p : v_goal )
  v_isgoal[ p ] = true;
 for( Index o = 0 ; o < f_no ; ++o )
  v_cost[ o ] = o < f_nops ? f_pb.get_Op( o ).f_cost : 0;  // axioms: 0
 v_cost[ f_no ] = 0;

 full_hmax( s );
 if( v_h[ f_gfact ] == Inf< double >() )
  return( Inf< double >() );

 // the rounds stop when h^max( G ) is 0 up to the rounding of the sums of
 // the costs, relative to its first value
 const double eps = 1e-9 * std::max( 1.0 , v_h[ f_gfact ] );
 double h = 0;
 std::vector< Index > cut;
 while( v_h[ f_gfact ] > eps ) {
  ++f_rounds;

  // the goal zone: the facts from which the goal fact is reached by arcs
  // of zero cost of the justification graph
  std::fill( v_mark.begin() , v_mark.end() , kNone );
  v_stack.clear();
  v_mark[ f_gfact ] = kGoal;
  v_stack.push_back( f_gfact );
  while( ! v_stack.empty() ) {
   const Index q = v_stack.back();
   v_stack.pop_back();
   const auto one = [ & ]( Index o ) {
    if( v_unsat[ o ] || ( v_cost[ o ] > 0 ) )
     return;
    const Index p = v_pcf[ o ];
    if( v_mark[ p ] == kNone ) {
     v_mark[ p ] = kGoal;
     v_stack.push_back( p );
     }
    };
   if( q == f_gfact )
    one( f_no );
   else
    for( Index k = v_achs[ q ] ; k < v_achs[ q + 1 ] ; ++k )
     one( v_ach[ k ] );
   }

  // V^0, from the facts of the state, and the cut: the operators with an
  // arc from V^0 into the goal zone
  cut.clear();
  const auto visit = [ & ]( Index p ) {
   if( v_mark[ p ] == kNone ) {
    v_mark[ p ] = kFront;
    v_stack.push_back( p );
    }
   };
  visit( f_true );
  for( Index v = 0 ; v < s.size() ; ++v )
   visit( v_first[ v ] + s[ v ] );
  while( ! v_stack.empty() ) {
   const Index p = v_stack.back();
   v_stack.pop_back();
   const auto one = [ & ]( Index o ) {
    if( v_unsat[ o ] || ( v_pcf[ o ] != p ) )
     return;
    for( auto q = add_begin( o ) ; q != add_end( o ) ; ++q )
     if( v_mark[ *q ] == kGoal ) {
      if( ! v_incut[ o ] ) {
       v_incut[ o ] = 1;
       cut.push_back( o );
       }
      }
     else
      visit( *q );
    };
   for( Index k = v_precs[ p ] ; k < v_precs[ p + 1 ] ; ++k )
    one( v_prec[ k ] );
   if( v_isgoal[ p ] )
    one( f_no );
   }

  // the goal operator costs 0, and hence never has an arc into the goal
  // zone from outside it; every operator of the cut has a positive cost
  if( cut.empty() )
   throw( std::logic_error( _prfx + "empty cut" ) );
  double m = Inf< double >();
  for( auto o : cut )
   m = std::min( m , v_cost[ o ] );
  h += m;

  for( auto o : cut ) {
   v_incut[ o ] = 0;
   v_cost[ o ] = ( v_cost[ o ] == m ) ? 0 : v_cost[ o ] - m;
   }
  if( lms ) {
   std::sort( cut.begin() , cut.end() );
   lms->push_back( { cut , m } );
   }

  // the decreases of h^max, from the add effects of the operators of the
  // cut, whose pcf does not change
  v_heap.clear();
  for( auto o : cut ) {
   const double val = v_h[ v_pcf[ o ] ] + v_cost[ o ];
   for( auto q = add_begin( o ) ; q != add_end( o ) ; ++q )
    if( val < v_h[ *q ] ) {
     v_h[ *q ] = val;
     push( *q , val );
     }
   }
  propagate();
  }

 return( h );

 }  // end( PlanningLMCut::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningLandmarks.cpp --------------------*/
/*--------------------------------------------------------------------------*/
