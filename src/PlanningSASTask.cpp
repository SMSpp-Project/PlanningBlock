/*--------------------------------------------------------------------------*/
/*------------------------ File PlanningSASTask.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the class PlanningSASTask, the compact form of the task
 * of a PlanningBlock that a search over its states reads, and of the class
 * PlanningFactLandmarks, its fact landmarks.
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
#include <bit>
#include <cmath>
#include <deque>
#include <iterator>
#include <numeric>
#include <stdexcept>

#include "PlanningSASTask.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the marks of a strong stubborn set, one array per thread: an entry is
/// set in the current state if it equals stamp, so that a new state clears
/// them all by a new stamp
struct StubbornMarks {
 std::vector< std::uint32_t > appl;     ///< the applicable operators
 std::vector< std::uint32_t > in;       ///< the operators of the set
 std::vector< std::uint32_t > achall;   ///< the facts whose achievers are in
 std::vector< std::uint32_t > achapp;   ///< ... whose applicable ones are in
 std::vector< std::uint32_t > con;      ///< ... whose applicable consumers
 std::vector< std::uint32_t > queue;    ///< the operators to process
 std::uint32_t stamp = 0;               ///< the stamp of the current state

 /// a new stamp, the arrays sized for nops operators and natoms facts
 void start( std::size_t nops , std::size_t natoms ) {
  if( ( appl.size() < nops ) || ( achall.size() < natoms ) ||
      ( stamp == 0xFFFFFFFF ) ) {
   const auto n = std::max( appl.size() , nops );
   const auto a = std::max( achall.size() , natoms );
   appl.assign( n , 0 );
   in.assign( n , 0 );
   achall.assign( a , 0 );
   achapp.assign( a , 0 );
   con.assign( a , 0 );
   stamp = 0;
   }
  ++stamp;
  queue.clear();
  }
 };

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS OF PlanningSASTask ----------------------*/
/*--------------------------------------------------------------------------*/

PlanningSASTask::PlanningSASTask( const PlanningBlock & pb ) : f_pb( pb )
{
 // the variables and their fields: by decreasing width, each in the first
 // word with room for it, the derived ones after the primary ones
 const auto n = pb.get_NVars();
 f_axioms = pb.has_axioms();
 if( f_axioms ) {
  v_isder.resize( n );
  for( Block::Index v = 0 ; v < n ; ++v )
   v_isder[ v ] = pb.is_derived( v );
  }
 v_range.resize( n );
 v_field.resize( n );
 std::vector< std::uint32_t > width( n );
 for( Block::Index v = 0 ; v < n ; ++v ) {
  v_range[ v ] = std::uint32_t( pb.get_Domain( v ) );
  if( v_range[ v ] == 0 )
   throw( std::invalid_argument( "PlanningSASTask::PlanningSASTask: a "
				 "variable has no value" ) );
  width[ v ] = std::uint32_t( std::bit_width( v_range[ v ] - 1 ) );
  if( width[ v ] > 32 )
   throw( std::invalid_argument( "PlanningSASTask::PlanningSASTask: a "
				 "variable has too many values" ) );
  }
 std::vector< std::uint32_t > order( n );
 std::iota( order.begin() , order.end() , 0 );
 std::stable_sort( order.begin() , order.end() ,
		   [ & ]( auto a , auto b ) {
		    if( is_derived( a ) != is_derived( b ) )
		     return( is_derived( b ) );
		    return( width[ a ] > width[ b ] ); } );
 std::vector< std::uint32_t > used;  // the bits used in each word
 std::size_t dfirst = 0;             // the first word for the derived ones
 bool primary = true;
 for( auto v : order ) {
  auto & f = v_field[ v ];
  f.mask = width[ v ] ? ( Word( 1 ) << width[ v ] ) - 1 : 0;
  f.word = f.shift = 0;
  if( ! width[ v ] )
   continue;
  if( primary && is_derived( v ) ) {
   primary = false;
   dfirst = used.empty() ? 0 : used.size() - 1;
   }
  std::size_t w = dfirst;
  while( ( w < used.size() ) && ( used[ w ] + width[ v ] > 64 ) )
   ++w;
  if( w == used.size() )
   used.push_back( 0 );
  f.word = std::uint32_t( w );
  f.shift = used[ w ];
  used[ w ] += width[ v ];
  }
 f_words = used.size();

 // the facts: those of variable v from v_atombeg[ v ]
 v_atombeg.resize( n + 1 );
 v_atombeg[ 0 ] = 0;
 for( Block::Index v = 0 ; v < n ; ++v )
  v_atombeg[ v + 1 ] = v_atombeg[ v ] + v_range[ v ];

 // the available operators, with their preconditions and effects by
 // increasing variable, those that ask two values of a variable left out
 const auto value_of = [ & ]( Block::Index v , Block::Index d ) {
  if( ( v >= n ) || ( d >= v_range[ v ] ) )
   throw( std::invalid_argument( "PlanningSASTask::PlanningSASTask: a "
				 "condition out of the ranges" ) );
  return( Fact{ std::uint32_t( v ) , std::uint32_t( d ) } );
  };
 const auto by_var = []( const Fact & a , const Fact & b ) {
  return( ( a.var < b.var ) || ( ( a.var == b.var ) &&
				 ( a.value < b.value ) ) );
  };
 // the facts of v_cond from v_cond[ cb ], as words of a state
 const auto by_words = [ & ]( std::size_t cb ) {
  for( auto k = cb ; k < v_cond.size() ; ++k ) {
   const auto & f = v_field[ v_cond[ k ].var ];
   if( ! f.mask )
    continue;
   auto it = std::find_if( v_condw.begin() + v_ceff.back().f_wbeg ,
			   v_condw.end() , [ & ]( const WordBits & b ) {
			    return( b.word == f.word ); } );
   if( it == v_condw.end() ) {
    v_condw.push_back( { f.word , 0 , 0 } );
    it = v_condw.end() - 1;
    }
   it->mask |= f.mask << f.shift;
   it->bits |= Word( v_cond[ k ].value ) << f.shift;
   }
  };
 f_condeff = pb.has_conditional_effects();
 v_prebeg.push_back( 0 );
 if( f_axioms )
  v_gprebeg.push_back( 0 );
 v_effbeg.push_back( 0 );
 v_effwbeg.push_back( 0 );
 v_reffbeg.push_back( 0 );
 if( f_condeff )
  v_cebeg.push_back( 0 );
 std::vector< Fact > pre , eff , cnd;
 std::vector< int > last( n , -1 );  // the last unconditional effect
 for( Block::Index o = 0 ; o < pb.get_NOps() ; ++o ) {
  if( ! pb.get_available( o ) )
   continue;
  const auto & op = pb.get_Op( o );
  pre.clear();
  eff.clear();
  for( const auto & [ v , d ] : op.f_prevail )
   pre.push_back( value_of( v , d ) );
  for( const auto & e : op.f_effect )
   if( e.f_pre >= 0 )
    pre.push_back( value_of( e.f_var , Block::Index( e.f_pre ) ) );
  std::sort( pre.begin() , pre.end() , by_var );
  pre.erase( std::unique( pre.begin() , pre.end() ,
			  []( const Fact & a , const Fact & b ) {
			   return( ( a.var == b.var ) &&
				   ( a.value == b.value ) ); } ) ,
	     pre.end() );
  if( std::adjacent_find( pre.begin() , pre.end() ,
			  []( const Fact & a , const Fact & b ) {
			   return( a.var == b.var ); } ) != pre.end() )
   continue;  // two values of a variable: it never applies

  // the value of v in pre( o ), -1 if none
  const auto in_pre = [ & ]( std::uint32_t v ) -> int {
   auto it = std::lower_bound( pre.begin() , pre.end() , Fact{ v , 0 } ,
			       by_var );
   return( ( ( it != pre.end() ) && ( it->var == v ) ) ? int( it->value )
	                                               : -1 );
   };
  // each effect: -1 if it never fires, 0 if it always does, 1 otherwise,
  // with the conditions that pre( o ) does not imply
  const auto & effs = op.f_effect;
  std::vector< int > kind( effs.size() , 0 );
  std::vector< std::vector< Fact > > cond( effs.size() );
  for( std::size_t i = 0 ; i < effs.size() ; ++i ) {
   for( const auto & [ w , d ] : effs[ i ].f_cond ) {
    const auto c = value_of( w , d );
    const int p = in_pre( c.var );
    if( p == int( c.value ) )
     continue;
    if( ( p >= 0 ) ||
	std::any_of( cond[ i ].begin() , cond[ i ].end() ,
		     [ & ]( const Fact & x ) {
		      return( ( x.var == c.var ) && ( x.value != c.value ) );
		      } ) ) {
     kind[ i ] = -1;
     break;
     }
    cond[ i ].push_back( c );
    kind[ i ] = 1;
    }
   if( kind[ i ] == 1 )
    for( const auto & c : cond[ i ] )
     f_dcond = f_dcond || is_derived( c.var );
   if( kind[ i ] == 0 )
    last[ effs[ i ].f_var ] = int( i );
   }
  // the unconditional effects, one per variable, the last one on it
  eff.clear();
  for( std::size_t i = 0 ; i < effs.size() ; ++i )
   if( ( kind[ i ] == 0 ) && ( last[ effs[ i ].f_var ] == int( i ) ) )
    eff.push_back( value_of( effs[ i ].f_var , effs[ i ].f_post ) );
  std::sort( eff.begin() , eff.end() , by_var );
  // the relaxed effects: these and those of the conditional effects after
  // the last unconditional one on their variable
  cnd = eff;
  for( std::size_t i = 0 ; i < effs.size() ; ++i )
   if( ( kind[ i ] == 1 ) && ( last[ effs[ i ].f_var ] < int( i ) ) ) {
    const auto f = value_of( effs[ i ].f_var , effs[ i ].f_post );
    cnd.push_back( f );
    v_ceff.push_back( { f , { 0 , 0 , 0 } ,
			std::uint32_t( v_cond.size() ) , 0 ,
			std::uint32_t( v_condw.size() ) , 0 } );
    const auto cb = v_cond.size();
    std::sort( cond[ i ].begin() , cond[ i ].end() , by_var );
    v_cond.insert( v_cond.end() , cond[ i ].begin() , cond[ i ].end() );
    by_words( cb );
    auto & ce = v_ceff.back();
    ce.f_cend = std::uint32_t( v_cond.size() );
    ce.f_wend = std::uint32_t( v_condw.size() );
    if( const auto & fd = v_field[ f.var ] ; fd.mask )
     ce.f_w = { fd.word , fd.mask << fd.shift , Word( f.value ) << fd.shift };
    }
  for( const auto & e : effs )
   last[ e.f_var ] = -1;
  std::sort( cnd.begin() , cnd.end() , by_var );
  cnd.erase( std::unique( cnd.begin() , cnd.end() ,
			  []( const Fact & a , const Fact & b ) {
			   return( ( a.var == b.var ) &&
				   ( a.value == b.value ) ); } ) ,
	     cnd.end() );
  v_reff.insert( v_reff.end() , cnd.begin() , cnd.end() );
  v_reffbeg.push_back( std::uint32_t( v_reff.size() ) );
  if( f_condeff )
   v_cebeg.push_back( std::uint32_t( v_ceff.size() ) );

  v_pbop.push_back( o );
  v_cost.push_back( op.f_cost );
  f_integer = f_integer && ( op.f_cost == std::floor( op.f_cost ) );
  f_maxcost = std::max( f_maxcost , op.f_cost );
  if( f_axioms ) {  // the generator tests all, the description the primary
   v_gpre.insert( v_gpre.end() , pre.begin() , pre.end() );
   v_gprebeg.push_back( std::uint32_t( v_gpre.size() ) );
   pre.erase( std::remove_if( pre.begin() , pre.end() ,
			      [ & ]( const Fact & f ) {
			       return( is_derived( f.var ) ); } ) ,
	      pre.end() );
   }
  v_pre.insert( v_pre.end() , pre.begin() , pre.end() );
  v_prebeg.push_back( std::uint32_t( v_pre.size() ) );
  v_eff.insert( v_eff.end() , eff.begin() , eff.end() );
  v_effbeg.push_back( std::uint32_t( v_eff.size() ) );
  const auto first = v_effw.size();
  for( const auto & e : eff ) {
   const auto & f = v_field[ e.var ];
   if( ! f.mask )
    continue;
   auto it = std::find_if( v_effw.begin() + first , v_effw.end() ,
			   [ & ]( const WordBits & b ) {
			    return( b.word == f.word ); } );
   if( it == v_effw.end() ) {
    v_effw.push_back( { f.word , 0 , 0 } );
    it = v_effw.end() - 1;
    }
   it->mask |= f.mask << f.shift;
   it->bits |= Word( e.value ) << f.shift;
   }
  v_effwbeg.push_back( std::uint32_t( v_effw.size() ) );
  }

 // the goal, also by word, the words with the derived facts as well
 for( const auto & [ v , d ] : pb.get_Goal() )
  v_goal.push_back( value_of( v , d ) );
 std::sort( v_goal.begin() , v_goal.end() , by_var );
 for( const auto & g : v_goal ) {
  const auto & f = v_field[ g.var ];
  if( ! f.mask )
   continue;
  auto it = std::find_if( v_goalw.begin() , v_goalw.end() ,
			  [ & ]( const WordBits & b ) {
			   return( b.word == f.word ); } );
  if( it == v_goalw.end() ) {
   v_goalw.push_back( { f.word , 0 , 0 } );
   it = v_goalw.end() - 1;
   }
  it->mask |= f.mask << f.shift;
  it->bits |= Word( g.value ) << f.shift;
  }
 v_goal.erase( std::remove_if( v_goal.begin() , v_goal.end() ,
			       [ & ]( const Fact & f ) {
				return( is_derived( f.var ) ); } ) ,
	       v_goal.end() );

 // the successor generator
 const auto nops = v_cost.size();
 v_genpos.assign( nops , 0 );
 std::vector< std::uint32_t > ops( nops );
 std::iota( ops.begin() , ops.end() , 0 );
 build_node( ops );
 v_genpos.clear();
 v_genpos.shrink_to_fit();

 // the achievers and the consumers of the facts: an operator that asks
 // v = d and gives it does not achieve it
 const auto natoms = v_atombeg[ n ];
 v_achbeg.assign( natoms + 1 , 0 );
 v_conbeg.assign( natoms + 1 , 0 );
 const auto achieves = [ & ]( std::uint32_t o , const Fact & e ) {
  for( const auto & p : preconditions( o ) )
   if( p.var == e.var )
    return( p.value != e.value );
  return( true );
  };
 for( std::uint32_t o = 0 ; o < nops ; ++o ) {
  for( const auto & p : preconditions( o ) )
   ++v_conbeg[ atom( p.var , p.value ) + 1 ];
  for( const auto & e : relaxed_effects( o ) )
   if( achieves( o , e ) )
    ++v_achbeg[ atom( e.var , e.value ) + 1 ];
  }
 std::partial_sum( v_achbeg.begin() , v_achbeg.end() , v_achbeg.begin() );
 std::partial_sum( v_conbeg.begin() , v_conbeg.end() , v_conbeg.begin() );
 v_ach.resize( v_achbeg[ natoms ] );
 v_con.resize( v_conbeg[ natoms ] );
 std::vector< std::uint32_t > fa( v_achbeg.begin() , v_achbeg.end() - 1 );
 std::vector< std::uint32_t > fc( v_conbeg.begin() , v_conbeg.end() - 1 );
 for( std::uint32_t o = 0 ; o < nops ; ++o ) {
  for( const auto & p : preconditions( o ) )
   v_con[ fc[ atom( p.var , p.value ) ]++ ] = o;
  for( const auto & e : relaxed_effects( o ) )
   if( achieves( o , e ) )
    v_ach[ fa[ atom( e.var , e.value ) ]++ ] = o;
  }

 if( ! f_axioms )
  return;

 // the defaults of the derived variables, by word
 for( Block::Index v = 0 ; v < n ; ++v ) {
  const auto & f = v_field[ v ];
  if( ( ! v_isder[ v ] ) || ( ! f.mask ) )
   continue;
  auto it = std::find_if( v_dreset.begin() , v_dreset.end() ,
			  [ & ]( const WordBits & b ) {
			   return( b.word == f.word ); } );
  if( it == v_dreset.end() ) {
   v_dreset.push_back( { f.word , 0 , 0 } );
   it = v_dreset.end() - 1;
   }
  it->mask |= f.mask << f.shift;
  it->bits |= Word( pb.get_Init()[ v ] ) << f.shift;
  }

 // the rules by the layer of their head, in the order of the PlanningBlock
 // within a layer, and for each fact of a derived variable the rules of
 // its layer that ask it
 const auto & axs = pb.get_axioms();
 std::vector< std::uint32_t > rord( axs.size() );
 std::iota( rord.begin() , rord.end() , 0 );
 std::stable_sort( rord.begin() , rord.end() ,
		   [ & ]( auto a , auto b ) {
		    return( pb.get_layer( axs[ a ].f_var ) <
			    pb.get_layer( axs[ b ].f_var ) ); } );
 std::vector< std::vector< std::uint32_t > > watch( natoms );
 for( auto a : rord ) {
  const auto & ax = axs[ a ];
  const auto r = std::uint32_t( v_rule.size() );
  const int l = pb.get_layer( ax.f_var );
  if( ( r == 0 ) || ( l != pb.get_layer( axs[ rord[ r - 1 ] ].f_var ) ) )
   v_rlaybeg.push_back( r );
  const auto h = value_of( ax.f_var , ax.f_value );
  const auto & fd = v_field[ h.var ];
  v_rule.push_back( { { fd.word , fd.mask << fd.shift ,
			Word( h.value ) << fd.shift } , h ,
		      std::uint32_t( v_rbody.size() ) , 0 } );
  for( const auto & [ w , d ] : ax.f_body ) {
   const auto b = value_of( w , d );
   v_rbody.push_back( b );
   if( pb.get_layer( w ) == l )
    watch[ atom( b.var , b.value ) ].push_back( r );
   }
  v_rule.back().f_bend = std::uint32_t( v_rbody.size() );
  }
 v_rlaybeg.push_back( std::uint32_t( v_rule.size() ) );
 v_watchbeg.assign( natoms + 1 , 0 );
 for( std::uint32_t a = 0 ; a < natoms ; ++a )
  v_watchbeg[ a + 1 ] = v_watchbeg[ a ] + std::uint32_t( watch[ a ].size() );
 for( const auto & w : watch )
  v_watch.insert( v_watch.end() , w.begin() , w.end() );
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::apply_conditional( std::uint32_t o , Word * s ) const
{
 // the conditions are tested on the words before o
 thread_local std::vector< Word > old;
 old.assign( s , s + f_words );
 for( auto k = v_effwbeg[ o ] ; k < v_effwbeg[ o + 1 ] ; ++k ) {
  const auto & e = v_effw[ k ];
  s[ e.word ] = ( s[ e.word ] & ~e.mask ) | e.bits;
  }
 for( auto k = v_cebeg[ o ] ; k < v_cebeg[ o + 1 ] ; ++k ) {
  const auto & c = v_ceff[ k ];
  bool fires = true;
  for( auto j = c.f_wbeg ; j < c.f_wend ; ++j ) {
   const auto & w = v_condw[ j ];
   if( ( old[ w.word ] & w.mask ) != w.bits ) {
    fires = false;
    break;
    }
   }
  if( fires && c.f_w.mask )
   s[ c.f_w.word ] = ( s[ c.f_w.word ] & ~c.f_w.mask ) | c.f_w.bits;
  }
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::evaluate( Word * s ) const
{
 // the derived variables at their defaults, then each layer: the counter
 // of each rule is the number of the facts of its body that do not hold,
 // those of the same layer being values other than the default, which hold
 // only once a rule has set them; a rule whose counter is 0 fires, and
 // the variable it sets, at most once since all its rules give one value,
 // decreases the counters of the rules of the layer that ask that value
 for( const auto & b : v_dreset )
  s[ b.word ] = ( s[ b.word ] & ~b.mask ) | b.bits;
 thread_local std::vector< std::uint32_t > cnt , queue;
 cnt.resize( v_rule.size() );
 for( std::size_t l = 0 ; l + 1 < v_rlaybeg.size() ; ++l ) {
  queue.clear();
  for( auto r = v_rlaybeg[ l ] ; r < v_rlaybeg[ l + 1 ] ; ++r ) {
   const auto & ru = v_rule[ r ];
   std::uint32_t c = 0;
   for( auto k = ru.f_bbeg ; k < ru.f_bend ; ++k )
    if( value( s , v_rbody[ k ].var ) != v_rbody[ k ].value )
     ++c;
   cnt[ r ] = c;
   if( c == 0 )
    queue.push_back( r );
   }
  while( ! queue.empty() ) {
   const auto r = queue.back();
   queue.pop_back();
   const auto & ru = v_rule[ r ];
   if( value( s , ru.f_fact.var ) == ru.f_fact.value )
    continue;
   s[ ru.f_head.word ] = ( s[ ru.f_head.word ] & ~ru.f_head.mask ) |
                         ru.f_head.bits;
   const auto a = atom( ru.f_fact.var , ru.f_fact.value );
   for( auto k = v_watchbeg[ a ] ; k < v_watchbeg[ a + 1 ] ; ++k )
    if( --cnt[ v_watch[ k ] ] == 0 )
     queue.push_back( v_watch[ k ] );
   }
  }
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::pack( const std::vector< Block::Index > & x ,
			    Word * s ) const
{
 std::fill( s , s + f_words , Word( 0 ) );
 for( std::size_t v = 0 ; v < v_field.size() ; ++v ) {
  const auto & f = v_field[ v ];
  s[ f.word ] |= ( Word( x[ v ] ) & f.mask ) << f.shift;
  }
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::unpack( const Word * s ,
			      std::vector< Block::Index > & x ) const
{
 x.resize( v_field.size() );
 for( std::uint32_t v = 0 ; v < x.size() ; ++v )
  x[ v ] = Block::Index( value( s , v ) );
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::values( const Word * s ,
			      std::span< std::uint32_t > x ) const
{
 for( std::uint32_t v = 0 ; v < x.size() ; ++v )
  x[ v ] = value( s , v );
 }

/*--------------------------------------------------------------------------*/

std::uint32_t PlanningSASTask::build_node( std::vector< std::uint32_t > & ops )
{
 const auto node = std::uint32_t( v_gen.size() );
 v_gen.push_back( { kNone , 0 , kNone , 0 , 0 } );

 // the operators whose preconditions have all been tested stay here, the
 // others go down by the least variable of their first precondition not
 // yet tested
 std::vector< std::uint32_t > rest;
 const auto beg = std::uint32_t( v_genop.size() );
 std::uint32_t var = kNone;
 for( auto o : ops ) {
  if( v_genpos[ o ] == gen_pre_size( o ) )
   v_genop.push_back( o );
  else {
   rest.push_back( o );
   var = std::min( var , gen_pre( o )[ v_genpos[ o ] ].var );
   }
  }
 v_gen[ node ].f_opbeg = beg;
 v_gen[ node ].f_opend = std::uint32_t( v_genop.size() );
 ops.clear();
 ops.shrink_to_fit();
 if( rest.empty() )
  return( node );

 std::vector< std::vector< std::uint32_t > > byval( v_range[ var ] );
 std::vector< std::uint32_t > dontcare;
 for( auto o : rest ) {
  const auto & f = gen_pre( o )[ v_genpos[ o ] ];
  if( f.var == var ) {
   ++v_genpos[ o ];
   byval[ f.value ].push_back( o );
   }
  else
   dontcare.push_back( o );
  }
 rest.clear();
 rest.shrink_to_fit();

 const auto child = std::uint32_t( v_genchild.size() );
 v_genchild.resize( child + v_range[ var ] , kNone );
 v_gen[ node ].f_var = var;
 v_gen[ node ].f_child = child;
 for( std::uint32_t d = 0 ; d < byval.size() ; ++d )
  if( ! byval[ d ].empty() ) {
   const auto c = build_node( byval[ d ] );
   v_genchild[ child + d ] = c;
   }
 if( ! dontcare.empty() ) {
  const auto c = build_node( dontcare );
  v_gen[ node ].f_dontcare = c;
  }
 return( node );
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::visit( std::uint32_t n , const Word * s ,
			     std::vector< std::uint32_t > & ops ) const
{
 for( ; ; ) {
  const auto & g = v_gen[ n ];
  ops.insert( ops.end() , v_genop.begin() + g.f_opbeg ,
	      v_genop.begin() + g.f_opend );
  if( g.f_var == kNone )
   return;
  const auto c = v_genchild[ g.f_child + value( s , g.f_var ) ];
  if( g.f_dontcare == kNone ) {
   if( c == kNone )
    return;
   n = c;
   }
  else {
   if( c != kNone )
    visit( c , s , ops );
   n = g.f_dontcare;
   }
  }
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::applicable( const Word * s ,
				  std::vector< std::uint32_t > & ops ) const
{
 ops.clear();
 if( ! v_gen.empty() )
  visit( 0 , s , ops );
 std::sort( ops.begin() , ops.end() );
 }

/*--------------------------------------------------------------------------*/

void PlanningSASTask::strong_stubborn_set( const Word * s ,
				  std::vector< std::uint32_t > & ops ) const
{
 if( f_condeff || f_axioms )  // the interference does not hold
  return;

 thread_local StubbornMarks m;
 m.start( v_cost.size() , v_atombeg.back() );
 const auto st = m.stamp;
 for( auto o : ops )
  m.appl[ o ] = st;

 const auto add = [ & ]( std::uint32_t o ) {
  if( m.in[ o ] != st ) {
   m.in[ o ] = st;
   m.queue.push_back( o );
   }
  };
 // all the achievers of the fact a, the necessary enabling set of a
 const auto achievers = [ & ]( std::uint32_t a ) {
  if( m.achall[ a ] == st )
   return;
  m.achall[ a ] = m.achapp[ a ] = st;
  for( auto k = v_achbeg[ a ] ; k < v_achbeg[ a + 1 ] ; ++k )
   add( v_ach[ k ] );
  };
 // the applicable achievers of the fact a
 const auto app_achievers = [ & ]( std::uint32_t a ) {
  if( m.achapp[ a ] == st )
   return;
  m.achapp[ a ] = st;
  for( auto k = v_achbeg[ a ] ; k < v_achbeg[ a + 1 ] ; ++k )
   if( m.appl[ v_ach[ k ] ] == st )
    add( v_ach[ k ] );
  };
 // the applicable consumers of the fact a
 const auto app_consumers = [ & ]( std::uint32_t a ) {
  if( m.con[ a ] == st )
   return;
  m.con[ a ] = st;
  for( auto k = v_conbeg[ a ] ; k < v_conbeg[ a + 1 ] ; ++k )
   if( m.appl[ v_con[ k ] ] == st )
    add( v_con[ k ] );
  };

 // the first unsatisfied fact of the goal
 bool goal = true;
 for( const auto & g : v_goal )
  if( value( s , g.var ) != g.value ) {
   achievers( atom( g.var , g.value ) );
   goal = false;
   break;
   }
 if( goal )
  return;

 for( std::size_t i = 0 ; i < m.queue.size() ; ++i ) {
  const auto o = m.queue[ i ];
  const auto pre = preconditions( o );
  if( m.appl[ o ] == st ) {
   // the applicable operators that interfere with o
   auto p = pre.begin();
   for( const auto & e : effects( o ) ) {
    while( ( p != pre.end() ) && ( p->var < e.var ) ) {
     for( std::uint32_t d = 0 ; d < v_range[ p->var ] ; ++d )
      if( d != p->value )
       app_achievers( atom( p->var , d ) );
     ++p;
     }
    const bool asked = ( p != pre.end() ) && ( p->var == e.var );
    if( asked )
     ++p;
    const auto cur = value( s , e.var );
    if( e.value != cur )
     app_consumers( atom( e.var , cur ) );
    for( std::uint32_t d = 0 ; d < v_range[ e.var ] ; ++d )
     if( asked || ( d != e.value ) )
      app_achievers( atom( e.var , d ) );
    }
   for( ; p != pre.end() ; ++p )
    for( std::uint32_t d = 0 ; d < v_range[ p->var ] ; ++d )
     if( d != p->value )
      app_achievers( atom( p->var , d ) );
   }
  else {
   // a necessary enabling set of o: the achievers of an unsatisfied
   // precondition, one already in the set if there is one
   std::uint32_t first = kNone;
   bool done = false;
   for( const auto & p : pre )
    if( value( s , p.var ) != p.value ) {
     const auto a = atom( p.var , p.value );
     if( m.achall[ a ] == st ) {
      done = true;
      break;
      }
     if( first == kNone )
      first = a;
     }
   if( ( ! done ) && ( first != kNone ) )
    achievers( first );
   }
  }

 ops.erase( std::remove_if( ops.begin() , ops.end() ,
			    [ & ]( std::uint32_t o ) {
			     return( m.in[ o ] != st ); } ) , ops.end() );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF PlanningFactLandmarks --------------------*/
/*--------------------------------------------------------------------------*/

PlanningFactLandmarks::PlanningFactLandmarks( const PlanningSASTask & task )
{
 const auto n = task.num_variables();
 const auto no = task.num_operators();
 v_atombeg.resize( n + 1 );
 v_atombeg[ 0 ] = 0;
 for( std::uint32_t v = 0 ; v < n ; ++v )
  v_atombeg[ v + 1 ] = v_atombeg[ v ] + std::uint32_t( task.range( v ) );
 const auto nf = v_atombeg[ n ];
 std::vector< Fact > fact( nf );
 for( std::uint32_t v = 0 ; v < n ; ++v )
  for( std::uint32_t d = 0 ; d < task.range( v ) ; ++d )
   fact[ v_atombeg[ v ] + d ] = { v , d };

 // the consumers and the achievers of each fact
 std::vector< std::vector< std::uint32_t > > con( nf ) , ach( nf );
 std::vector< std::uint32_t > left( no );
 for( std::uint32_t o = 0 ; o < no ; ++o ) {
  for( const auto & f : task.preconditions( o ) )
   con[ atom( f ) ].push_back( o );
  for( const auto & f : task.relaxed_effects( o ) )
   ach[ atom( f ) ].push_back( o );
  left[ o ] = std::uint32_t( task.preconditions( o ).size() );
  }

 // the relaxed exploration by layers: an operator applies once its last
 // precondition is reached, and its effects are one layer further
 std::vector< Block::Index > x0;
 {
  std::vector< PlanningSASTask::Word > w( std::max< std::size_t >(
						       task.words() , 1 ) );
  task.initial_state( w.data() );
  task.unpack( w.data() , x0 );
  }
 v_init.assign( x0.begin() , x0.end() );
 v_layer.assign( nf , kUnreached );
 std::deque< std::uint32_t > queue;
 for( std::uint32_t v = 0 ; v < n ; ++v ) {
  const auto a = v_atombeg[ v ] + std::uint32_t( x0[ v ] );
  v_layer[ a ] = 0;
  queue.push_back( a );
  }
 const auto fire = [ & ]( std::uint32_t o , std::uint32_t l ) {
  for( const auto & f : task.relaxed_effects( o ) )
   if( v_layer[ atom( f ) ] == kUnreached ) {
    v_layer[ atom( f ) ] = l;
    queue.push_back( atom( f ) );
    }
  };
 for( std::uint32_t o = 0 ; o < no ; ++o )
  if( left[ o ] == 0 )
   fire( o , 1 );
 while( ! queue.empty() ) {
  const auto p = queue.front();
  queue.pop_front();
  for( auto o : con[ p ] )
   if( --left[ o ] == 0 )
    fire( o , v_layer[ p ] + 1 );
  }

 // the fixed point over the reached operators, each processed again when
 // the set of one of its preconditions changes; the sets are sorted
 std::vector< std::vector< std::uint32_t > > lm( nf );
 std::vector< char > def( nf , 0 ) , queued( no , 0 );
 for( std::uint32_t p = 0 ; p < nf ; ++p )
  if( v_layer[ p ] == 0 ) {
   lm[ p ].assign( 1 , p );
   def[ p ] = 1;
   }
 std::deque< std::uint32_t > work;
 for( std::uint32_t o = 0 ; o < no ; ++o )
  if( left[ o ] == 0 ) {
   work.push_back( o );
   queued[ o ] = 1;
   }
 std::vector< std::uint32_t > u , t;
 while( ! work.empty() ) {
  const auto o = work.front();
  work.pop_front();
  queued[ o ] = 0;
  bool ready = true;
  u.clear();
  for( const auto & f : task.preconditions( o ) ) {
   if( ! def[ atom( f ) ] ) {
    ready = false;
    break;
    }
   const auto & l = lm[ atom( f ) ];
   t.clear();
   std::set_union( u.begin() , u.end() , l.begin() , l.end() ,
		   std::back_inserter( t ) );
   u.swap( t );
   }
  if( ! ready )
   continue;
  for( const auto & f : task.relaxed_effects( o ) ) {
   const auto p = atom( f );
   if( v_layer[ p ] == 0 )
    continue;
   bool changed = false;
   if( ! def[ p ] ) {
    lm[ p ] = u;
    const auto at = std::lower_bound( lm[ p ].begin() , lm[ p ].end() , p );
    if( ( at == lm[ p ].end() ) || ( *at != p ) )
     lm[ p ].insert( at , p );
    def[ p ] = 1;
    changed = true;
    }
   else {
    t.clear();
    for( auto q : lm[ p ] )
     if( ( q == p ) || std::binary_search( u.begin() , u.end() , q ) )
      t.push_back( q );
    if( t.size() < lm[ p ].size() ) {
     lm[ p ].swap( t );
     changed = true;
     }
    }
   if( changed )
    for( auto c : con[ p ] )
     if( ( left[ c ] == 0 ) && ( ! queued[ c ] ) ) {
      work.push_back( c );
      queued[ c ] = 1;
      }
   }
  }

 // the landmarks of the goal
 std::vector< std::uint32_t > all;
 task.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t d ) {
  const auto g = v_atombeg[ v ] + d;
  if( ! def[ g ] ) {
   f_solvable = false;
   return;
   }
  t.clear();
  std::set_union( all.begin() , all.end() , lm[ g ].begin() ,
		  lm[ g ].end() , std::back_inserter( t ) );
  all.swap( t );
  } );
 if( ! f_solvable )
  return;
 for( auto p : all )
  v_lm.push_back( fact[ p ] );

 // the orderings: l before l' if l is in LM( l' ), necessary if l is in
 // the precondition of each reached achiever of l'
 for( std::uint32_t j = 0 ; j < all.size() ; ++j ) {
  const auto p = all[ j ];
  if( v_layer[ p ] == 0 )
   continue;
  for( auto q : lm[ p ] ) {
   if( q == p )
    continue;
   const auto i = std::uint32_t( std::lower_bound( all.begin() , all.end() ,
						   q ) - all.begin() );
   bool necessary = true;
   for( auto o : ach[ p ] ) {
    if( left[ o ] != 0 )
     continue;
    const auto pre = task.preconditions( o );
    if( std::none_of( pre.begin() , pre.end() , [ & ]( const Fact & f ) {
			return( atom( f ) == q ); } ) ) {
     necessary = false;
     break;
     }
    }
   v_ord.push_back( { i , j , necessary } );
   }
  }
 }

/*--------------------------------------------------------------------------*/

std::vector< std::vector< char > > PlanningFactLandmarks::possibly_before(
			       const PlanningSASTask & task , Fact l ) const
{
 const auto n = task.num_variables();
 const auto no = task.num_operators();
 const auto nf = v_atombeg[ n ];
 const auto la = atom( l );
 std::vector< std::vector< std::uint32_t > > con( nf );
 std::vector< std::uint32_t > left( no );
 std::vector< char > off( no , 0 );
 for( std::uint32_t o = 0 ; o < no ; ++o ) {
  // off if it gives la for sure, otherwise in a state where its
  // conditions fail it may be applied without giving la
  for( const auto & f : task.effects( o ) )
   if( atom( f ) == la )
    off[ o ] = 1;
  if( off[ o ] )
   continue;
  for( const auto & f : task.preconditions( o ) )
   con[ atom( f ) ].push_back( o );
  left[ o ] = std::uint32_t( task.preconditions( o ).size() );
  }
 std::vector< char > seen( nf , 0 );
 std::vector< std::uint32_t > stack;
 const auto reach = [ & ]( std::uint32_t a ) {
  if( ! seen[ a ] ) {
   seen[ a ] = 1;
   stack.push_back( a );
   }
  };
 const auto fire = [ & ]( std::uint32_t o ) {
  for( const auto & f : task.relaxed_effects( o ) )
   if( atom( f ) != la )
    reach( atom( f ) );
  };
 for( std::uint32_t v = 0 ; v < n ; ++v )
  reach( v_atombeg[ v ] + v_init[ v ] );
 for( std::uint32_t o = 0 ; o < no ; ++o )
  if( ( ! off[ o ] ) && ( left[ o ] == 0 ) )
   fire( o );
 while( ! stack.empty() ) {
  const auto p = stack.back();
  stack.pop_back();
  for( auto o : con[ p ] )
   if( --left[ o ] == 0 )
    fire( o );
  }
 std::vector< std::vector< char > > r( n );
 for( std::uint32_t v = 0 ; v < n ; ++v )
  r[ v ].assign( seen.begin() + v_atombeg[ v ] ,
		 seen.begin() + v_atombeg[ v + 1 ] );
 return( r );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File PlanningSASTask.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
