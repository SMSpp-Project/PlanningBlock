/*--------------------------------------------------------------------------*/
/*------------------------ File PlanningMutexes.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PlanningH2 class.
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

#include "PlanningMutexes.h"

#include <algorithm>

#include <bit>

#include <chrono>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------- AUXILIARY FUNCTIONS --------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the seconds on a steady clock
double now( void )
{
 return( std::chrono::duration< double >(
	   std::chrono::steady_clock::now().time_since_epoch() ).count() );
 }

/// whether the ordered vector \p v contains \p x
bool has( const std::vector< Block::Index > & v , Block::Index x )
{
 return( std::binary_search( v.begin() , v.end() , x ) );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------- METHODS OF PlanningH2 --------------------------*/
/*--------------------------------------------------------------------------*/

PlanningH2::PlanningH2( const PlanningBlock & pb )
{
 f_skip = pb.has_conditional_effects() || pb.has_axioms();
 f_nv = pb.get_NVars();
 v_first.assign( f_nv + 1 , 0 );
 for( Index v = 0 ; v < f_nv ; ++v )
  v_first[ v + 1 ] = v_first[ v ] + pb.get_Domain( v );
 f_nf = v_first[ f_nv ];
 f_words = ( f_nf + 63 ) / 64;
 v_var.resize( f_nf );
 for( Index v = 0 ; v < f_nv ; ++v )
  for( Index p = v_first[ v ] ; p < v_first[ v + 1 ] ; ++p )
   v_var[ p ] = v;

 for( Index v = 0 ; v < f_nv ; ++v )
  v_init.push_back( v_first[ v ] + pb.get_Init()[ v ] );
 for( const auto & [ v , d ] : pb.get_Goal() )
  v_goal.push_back( v_first[ v ] + d );
 std::sort( v_goal.begin() , v_goal.end() );
 v_goal.erase( std::unique( v_goal.begin() , v_goal.end() ) ,
	       v_goal.end() );

 const auto sort_unique = []( std::vector< Index > & v ) {
  std::sort( v.begin() , v.end() );
  v.erase( std::unique( v.begin() , v.end() ) , v.end() );
  };

 for( Index o = 0 ; ( o < pb.get_NOps() ) && ( ! f_skip ) ; ++o ) {
  if( ! pb.get_available( o ) )
   continue;
  v_ops.push_back( o );
  const auto & op = pb.get_Op( o );
  Step f , b;
  for( const auto & [ w , d ] : op.f_prevail )
   f.f_pre.push_back( v_first[ w ] + d );
  std::vector< Index > anypre;  // the variables set whatever their value
  for( const auto & e : op.f_effect ) {
   const Index post = v_first[ e.f_var ] + e.f_post;
   if( e.f_pre == int( e.f_post ) ) {  // a prevail condition
    f.f_pre.push_back( post );
    continue;
    }
   f.f_chg.push_back( e.f_var );
   f.f_add.push_back( post );
   if( e.f_pre >= 0 ) {
    f.f_pre.push_back( v_first[ e.f_var ] + Index( e.f_pre ) );
    b.f_add.push_back( v_first[ e.f_var ] + Index( e.f_pre ) );
    }
   else
    anypre.push_back( e.f_var );
   }
  sort_unique( f.f_pre );
  sort_unique( f.f_add );
  sort_unique( f.f_chg );
  for( auto p : f.f_pre )
   if( ! has( f.f_chg , v_var[ p ] ) )
    f.f_keep.push_back( p );

  // backward: from the facts true after o to its preconditions, the
  // variables that o sets whatever their value being free before it
  b.f_pre = f.f_add;
  b.f_pre.insert( b.f_pre.end() , f.f_keep.begin() , f.f_keep.end() );
  sort_unique( b.f_pre );
  sort_unique( b.f_add );
  sort_unique( anypre );
  b.f_free = anypre;
  b.f_keep = f.f_keep;
  b.f_chg = f.f_chg;

  v_fwd.push_back( std::move( f ) );
  v_bwd.push_back( std::move( b ) );
  }
 }  // end( PlanningH2::PlanningH2 )

/*--------------------------------------------------------------------------*/

bool PlanningH2::has_mutex( const std::vector< Index > & f ) const
{
 for( Index i = 0 ; i < f.size() ; ++i )
  for( Index j = i ; j < f.size() ; ++j )
   if( bit( v_me , f[ i ] , f[ j ] ) )
    return( true );
 return( false );

 }  // end( PlanningH2::has_mutex )

/*--------------------------------------------------------------------------*/

bool PlanningH2::pass( bool forward , double deadline )
{
 const auto & ops = forward ? v_fwd : v_bwd;
 const Index no = ops.size();
 std::fill( v_r.begin() , v_r.end() , 0 );

 // the steps of which each fact is a precondition, and those with none
 std::vector< Index > precs( f_nf + 1 , 0 ) , prec;
 std::vector< Index > nopre;
 for( Index o = 0 ; o < no ; ++o ) {
  for( auto p : ops[ o ].f_pre )
   ++precs[ p + 1 ];
  if( ops[ o ].f_pre.empty() )
   nopre.push_back( o );
  }
 for( Index p = 0 ; p < f_nf ; ++p )
  precs[ p + 1 ] += precs[ p ];
 prec.resize( precs[ f_nf ] );
 {
  std::vector< Index > pos( precs.begin() , precs.end() - 1 );
  for( Index o = 0 ; o < no ; ++o )
   for( auto p : ops[ o ].f_pre )
    prec[ pos[ p ]++ ] = o;
  }

 // the pairs of the preconditions still to be reached; a step whose facts
 // before or after it contain a mutex is never applied
 std::vector< Index > cnt( no );
 std::vector< char > fired( no , 0 ) , dead( no , 0 );
 for( Index o = 0 ; o < no ; ++o ) {
  const Index k = ops[ o ].f_pre.size();
  cnt[ o ] = k * ( k + 1 ) / 2;
  std::vector< Index > after = ops[ o ].f_add;
  after.insert( after.end() , ops[ o ].f_keep.begin() ,
		ops[ o ].f_keep.end() );
  dead[ o ] = has_mutex( ops[ o ].f_pre ) || has_mutex( after );
  }

 // the values that each free variable of a step may take before it, given
 // the facts it makes true and keeps, filled when it is applied
 std::vector< std::vector< Index > > fval( no );

 std::vector< std::uint64_t > stack;
 const auto add_pair = [ & ]( Index p , Index q ) {
  if( bit( v_r , p , q ) || bit( v_me , p , q ) )
   return;
  set( v_r , p , q );
  stack.push_back( ( std::uint64_t( p ) << 32 ) | q );
  };
 // a pair is reached only with its two facts
 const auto add = [ & ]( Index p , Index q ) {
  if( bit( v_me , p , q ) || bit( v_me , p , p ) || bit( v_me , q , q ) )
   return;
  add_pair( p , p );
  add_pair( q , q );
  add_pair( p , q );
  };

 // q true before step o, of a variable it does not change: q and the
 // facts after o, if q is pairwise reached with its preconditions
 const auto persist = [ & ]( Index o , Index q ) {
  const auto & s = ops[ o ];
  if( dead[ o ] || has( s.f_chg , v_var[ q ] ) ||
      has( s.f_free , v_var[ q ] ) || ( ! bit( v_r , q , q ) ) )
   return;
  for( auto p : s.f_pre )
   if( ! bit( v_r , p , q ) )
    return;
  for( auto a : s.f_add )
   if( bit( v_me , a , q ) )
    return;
  for( auto a : s.f_add )
   add( a , q );
  for( auto d : fval[ o ] )
   add( d , q );
  };

 const auto fire = [ & ]( Index o ) {
  fired[ o ] = 1;
  const auto & s = ops[ o ];
  std::vector< Index > after = s.f_add;
  after.insert( after.end() , s.f_keep.begin() , s.f_keep.end() );
  for( auto w : s.f_free ) {
   bool any = false;
   for( Index d = v_first[ w ] ; d < v_first[ w + 1 ] ; ++d ) {
    bool ok = ! bit( v_me , d , d );
    for( Index i = 0 ; ok && ( i < after.size() ) ; ++i )
     ok = ! bit( v_me , d , after[ i ] );
    if( ok ) {
     fval[ o ].push_back( d );
     any = true;
     }
    }
   if( ! any ) {  // the state before o is never relevant
    fval[ o ].clear();
    dead[ o ] = 1;
    return;
    }
   }
  for( Index i = 0 ; i < after.size() ; ++i )
   for( Index j = i ; j < after.size() ; ++j )
    add( after[ i ] , after[ j ] );
  for( auto d : fval[ o ] ) {
   for( auto a : after )
    add( d , a );
   for( auto d2 : fval[ o ] )
    if( v_var[ d2 ] != v_var[ d ] )
     add( d , d2 );
   add( d , d );
   }

  // the facts that persist: those reached with its first precondition, or
  // all those reached with none
  if( s.f_pre.empty() ) {
   for( Index q = 0 ; q < f_nf ; ++q )
    if( bit( v_r , q , q ) )
     persist( o , q );
   }
  else {
   const auto row = v_r.data() + s.f_pre.front() * f_words;
   for( Index k = 0 ; k < f_words ; ++k )
    for( std::uint64_t w = row[ k ] ; w ; w &= w - 1 )
     persist( o , k * 64 + Index( std::countr_zero( w ) ) );
   }
  };

 Index steps = 0;
 const auto drain = [ & ]() -> bool {
  while( ! stack.empty() ) {
   if( ( ++steps % 4096 == 0 ) && ( now() > deadline ) )
    return( false );
   const auto e = stack.back();
   stack.pop_back();
   const Index p = Index( e >> 32 );
   const Index q = Index( e & 0xffffffff );
   if( p == q ) {
    for( Index k = precs[ p ] ; k < precs[ p + 1 ] ; ++k ) {
     const Index o = prec[ k ];
     if( ( ! fired[ o ] ) && ( ! dead[ o ] ) && ( --cnt[ o ] == 0 ) )
      fire( o );
     }
    for( auto o : nopre )
     if( fired[ o ] )
      persist( o , p );
    continue;
    }
   // a pair of two preconditions counts once, from the first fact
   for( Index k = precs[ p ] ; k < precs[ p + 1 ] ; ++k ) {
    const Index o = prec[ k ];
    if( fired[ o ] )
     persist( o , q );
    else
     if( ( ! dead[ o ] ) && has( ops[ o ].f_pre , q ) &&
	 ( --cnt[ o ] == 0 ) )
      fire( o );
    }
   for( Index k = precs[ q ] ; k < precs[ q + 1 ] ; ++k ) {
    const Index o = prec[ k ];
    if( fired[ o ] )
     persist( o , p );
    }
   }
  return( true );
  };

 // the initial pairs: those of s_0 forward, and backward all those
 // consistent with the goal, the values allowed being in v_allow
 if( forward ) {
  for( Index i = 0 ; i < v_init.size() ; ++i )
   for( Index j = i ; j < v_init.size() ; ++j ) {
    add( v_init[ i ] , v_init[ j ] );
    if( ! drain() )
     return( false );
    }
  }
 else
  for( Index v = 0 ; v < f_nv ; ++v )
   for( auto p : v_allow[ v ] ) {
    add( p , p );
    for( Index w = v + 1 ; w < f_nv ; ++w )
     for( auto q : v_allow[ w ] )
      add( p , q );
    if( ! drain() )
     return( false );
    }
 for( auto o : nopre )
  if( ( ! fired[ o ] ) && ( ! dead[ o ] ) ) {
   fire( o );
   if( ! drain() )
    return( false );
   }
 return( true );

 }  // end( PlanningH2::pass )

/*--------------------------------------------------------------------------*/

int PlanningH2::compute( double max_time , double max_mbytes )
{
 const double deadline = now() + max_time;
 f_ok = false;
 v_dead.clear();
 f_unr = f_nmutex = f_passes = 0;

 if( f_skip ) {
  v_r.clear();
  v_me.clear();
  return( kSkipped );
  }

 const double bytes = 2.0 * double( f_nf ) * double( f_words ) * 8;
 if( bytes > max_mbytes * 1048576.0 ) {
  v_r.clear();
  v_me.clear();
  return( kMemory );
  }
 v_r.assign( f_nf * f_words , 0 );
 v_me.assign( f_nf * f_words , 0 );

 // the bits beyond the last fact in the last word of a row
 const Index tail = f_nf % 64;
 const std::uint64_t mask = tail ? ( std::uint64_t( 1 ) << tail ) - 1
                                 : ~std::uint64_t( 0 );

 // the mutexes grow by the pairs a pass has not reached; the count of
 // the new ones
 const auto absorb = [ & ]() -> std::uint64_t {
  std::uint64_t grown = 0;
  for( Index p = 0 ; p < f_nf ; ++p )
   for( Index k = 0 ; k < f_words ; ++k ) {
    auto & m = v_me[ p * f_words + k ];
    std::uint64_t nm = m | ~v_r[ p * f_words + k ];
    if( k + 1 == f_words )
     nm &= mask;
    grown += std::popcount( nm & ~m );
    m = nm;
    }
  return( grown );
  };

 // the values of each variable in the states that agree with the goal
 v_allow.assign( f_nv , {} );
 for( Index v = 0 ; v < f_nv ; ++v )
  for( Index p = v_first[ v ] ; p < v_first[ v + 1 ] ; ++p )
   v_allow[ v ].push_back( p );
 for( auto g : v_goal )
  v_allow[ v_var[ g ] ] = { g };

 int status = kDone;
 for( bool forward = true ; ; forward = ! forward ) {
  if( has_mutex( v_init ) || has_mutex( v_goal ) ) {
   status = kUnsolvable;
   break;
   }
  if( ! pass( forward , deadline ) ) {
   status = kTime;
   break;
   }
  const auto grown = absorb();
  f_ok = true;
  if( ( ++f_passes > 1 ) && ( grown == 0 ) )
   break;
  }
 v_r.clear();
 v_r.shrink_to_fit();

 if( ! f_ok ) {
  v_me.clear();
  return( status );
  }
 if( ( status != kUnsolvable ) &&
     ( has_mutex( v_init ) || has_mutex( v_goal ) ) )
  status = kUnsolvable;

 // the dead operators, all of them if there is no plan
 for( Index i = 0 ; i < v_ops.size() ; ++i ) {
  const auto & s = v_fwd[ i ];
  std::vector< Index > after = s.f_add;
  after.insert( after.end() , s.f_keep.begin() , s.f_keep.end() );
  if( ( status == kUnsolvable ) || has_mutex( s.f_pre ) ||
      has_mutex( after ) )
   v_dead.push_back( v_ops[ i ] );
  }

 for( Index p = 0 ; p < f_nf ; ++p ) {
  if( bit( v_me , p , p ) ) {
   ++f_unr;
   continue;
   }
  for( Index q = v_first[ v_var[ p ] + 1 ] ; q < f_nf ; ++q )
   if( ( ! bit( v_me , q , q ) ) && bit( v_me , p , q ) )
    ++f_nmutex;
  }

 return( status );

 }  // end( PlanningH2::compute )

/*--------------------------------------------------------------------------*/

std::vector< std::pair< PlanningH2::Prevail , PlanningH2::Prevail > >
PlanningH2::get_mutexes( void ) const
{
 std::vector< std::pair< Prevail , Prevail > > mx;
 if( ! f_ok )
  return( mx );
 for( Index p = 0 ; p < f_nf ; ++p ) {
  if( bit( v_me , p , p ) )
   continue;
  for( Index q = v_first[ v_var[ p ] + 1 ] ; q < f_nf ; ++q )
   if( ( ! bit( v_me , q , q ) ) && bit( v_me , p , q ) )
    mx.push_back( { { v_var[ p ] , p - v_first[ v_var[ p ] ] } ,
		    { v_var[ q ] , q - v_first[ v_var[ q ] ] } } );
  }
 return( mx );

 }  // end( PlanningH2::get_mutexes )

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningMutexes.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
