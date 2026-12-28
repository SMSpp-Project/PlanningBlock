/*--------------------------------------------------------------------------*/
/*------------------------- File PlanningMutexes.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningH2, the h^2 mutexes of a classical
 * planning task held by a PlanningBlock, computed forward from the initial
 * state and backward from the goal, alternately, with the facts that no
 * relevant state has and the operators that no plan can use.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PlanningMutexes
 #define __PlanningMutexes
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PlanningBlock.h"

#include <cstdint>

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup PlanningMutexes_CLASSES Classes in PlanningMutexes.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS PlanningH2 -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the h^2 mutexes of the task of a PlanningBlock, forward and backward
/** The PlanningH2 class computes the h^2 mutexes of the task
 * \f$ \Pi = ( V , O , s_0 , G , c ) \f$ of a PlanningBlock, i.e., pairs of
 * facts \f$ \{ p , q \} \f$ (a fact being a pair \f$ ( v , d ) \f$, and a
 * pair \f$ \{ p , p \} \f$ the fact alone) that no relevant state has, a
 * relevant state being one on a path from \f$ s_0 \f$ to a state that
 * agrees with \f$ G \f$, as Alc\'azar and Torralba (ICAPS 2015) do.
 *
 * The forward pass is the h^2 reachability from \f$ s_0 \f$: the pairs of
 * \f$ s_0 \f$ are reached, and an operator \f$ o \f$ whose preconditions
 * \f$ pre( o ) \f$ (its prevail conditions and the values its effects
 * require) are pairwise reached reaches the pairs of the facts true after
 * it (its new values and its prevail conditions), and, with each fact
 * \f$ q \f$ of a variable it does not change such that
 * \f$ pre( o ) \cup \{ q \} \f$ is pairwise reached, the pairs of
 * \f$ q \f$ and its new values. The backward pass is the same reachability
 * in the regression from the states that agree with \f$ G \f$ (all the
 * pairs consistent with \f$ G \f$ are reached at the start), operator
 * \f$ o \f$ going from the facts true after it to its preconditions, a
 * variable that \f$ o \f$ sets whatever its value taking any value before
 * it. In both, a pair known to be a mutex is never reached, and an operator
 * whose preconditions, or whose facts true after it, contain one is never
 * applied, since the state before or after it would not be relevant; the
 * pairs not reached by a pass are mutexes. The two passes alternate until
 * a pass finds no new mutex.
 *
 * The result is the set of the mutexes, the facts \f$ p \f$ with
 * \f$ \{ p , p \} \f$ a mutex (in no relevant state, unreachable from
 * \f$ s_0 \f$ or from which \f$ G \f$ cannot be reached) and the dead
 * operators, those whose preconditions or facts true after them contain a
 * mutex, which no plan has; if \f$ s_0 \f$ or \f$ G \f$ contains a mutex,
 * the task has no plan. Every mutex holds in the states reachable from
 * \f$ s_0 \f$ that can reach \f$ G \f$, hence in the search from
 * \f$ s_0 \f$, but not in the other states, nor with another goal.
 *
 * The pairs are bit matrices of \f$ |F|^2 \f$ bits, \f$ |F| \f$ the number
 * of facts, two of them, which must fit the memory given to compute(), as
 * the passes its time; the disabled operators of the PlanningBlock are left
 * out of the task. The PlanningH2 reads the PlanningBlock when it is
 * constructed, and it does not use it afterwards. */

class PlanningH2
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 using Index = Block::Index;  ///< the indices of variables and operators

 using Prevail = PlanningBlock::Prevail;  ///< a fact ( v , d )

 /// the outcome of compute()
 enum h2_status {
  kDone = 0 ,       ///< the passes have reached their fixed point
  kTime = 1 ,       ///< stopped by the time, with the passes completed
  kMemory = 2 ,     ///< the matrices do not fit the memory: no mutex
  kUnsolvable = 3 , ///< s_0 or G contains a mutex: the task has no plan
  kSkipped = 4      ///< the task has conditional effects: no mutex
  };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: reads the task of the PlanningBlock
 explicit PlanningH2( const PlanningBlock & pb );

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER METHODS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 /// computes the mutexes, within \p max_time seconds and \p max_mbytes MiB
 /** Computes the mutexes by passes forward and backward [see the class
  * comments] and returns the h2_status. If the time \p max_time runs out
  * during a pass, the mutexes are those of the passes completed before it,
  * none if the first forward pass is not completed; if the two matrices of
  * \f$ |F|^2 \f$ bits are larger than \p max_mbytes MiB, nothing is
  * computed. On a task with conditional effects, for which the passes are
  * not defined, nothing is computed either and kSkipped is returned. Every
  * method below reads the result of the last compute(). */

 int compute( double max_time = 10 , double max_mbytes = 256 );

/*--------------------------------------------------------------------------*/

 /// whether { ( v , d ) , ( w , e ) } is a mutex; with ( v , d ) = ( w , e )
 /// whether the fact is in no relevant state
 [[nodiscard]] bool is_mutex( Index v , Index d , Index w , Index e ) const {
  return( f_ok && bit( v_me , v_first[ v ] + d , v_first[ w ] + e ) );
  }

 /// whether the fact ( v , d ) is in some relevant state, as far as the
 /// mutexes tell
 [[nodiscard]] bool is_reachable( Index v , Index d ) const {
  return( ! is_mutex( v , d , v , d ) );
  }

 /// the dead operators, ordered by index
 [[nodiscard]] const std::vector< Index > & get_dead_ops( void ) const {
  return( v_dead );
  }

 /// the number of facts in no relevant state
 [[nodiscard]] Index get_unreachable_facts( void ) const { return( f_unr ); }

 /// the number of the mutexes { p , q } of facts of two different variables
 /// that are both in some relevant state
 [[nodiscard]] Index get_NMutexes( void ) const { return( f_nmutex ); }

 /// the mutexes { p , q } of facts of two different variables that are both
 /// in some relevant state, p of the smaller variable
 [[nodiscard]] std::vector< std::pair< Prevail , Prevail > > get_mutexes(
								void ) const;

 /// the number of passes completed by the last compute()
 [[nodiscard]] Index get_passes( void ) const { return( f_passes ); }

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE TYPES -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// an operator in the direction of a pass
 struct Step {
  std::vector< Index > f_pre;   ///< the facts it needs, ordered
  std::vector< Index > f_add;   ///< the facts it makes true
  std::vector< Index > f_free;  ///< the variables it leaves at any value
  std::vector< Index > f_keep;  ///< the facts of f_pre it does not change
  std::vector< Index > f_chg;   ///< the variables it changes, ordered
  };

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// whether bit { p , q } is set in the matrix m
 [[nodiscard]] bool bit( const std::vector< std::uint64_t > & m , Index p ,
			 Index q ) const {
  return( ( m[ p * f_words + q / 64 ] >> ( q % 64 ) ) & 1 );
  }

 /// sets bit { p , q } of the matrix m, both ways
 void set( std::vector< std::uint64_t > & m , Index p , Index q ) {
  m[ p * f_words + q / 64 ] |= std::uint64_t( 1 ) << ( q % 64 );
  m[ q * f_words + p / 64 ] |= std::uint64_t( 1 ) << ( p % 64 );
  }

 /// one pass, forward or backward [see the class comments]; false if the
 /// time runs out, the reached pairs being in v_r
 bool pass( bool forward , double deadline );

 /// whether a set of facts contains a mutex
 [[nodiscard]] bool has_mutex( const std::vector< Index > & f ) const;

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 Index f_nv;     ///< the number of variables
 Index f_nf;     ///< the number of facts
 Index f_words;  ///< the 64-bit words of a row of a matrix

 std::vector< Index > v_first;  ///< the first fact of each variable
 std::vector< Index > v_var;    ///< the variable of each fact

 std::vector< Index > v_init;   ///< the facts of the initial state
 std::vector< Index > v_goal;   ///< the facts of the goal
 std::vector< Index > v_ops;    ///< the available operators

 std::vector< Step > v_fwd;  ///< the available operators, forward
 std::vector< Step > v_bwd;  ///< the available operators, backward

 /// the facts of each variable in the states that agree with the goal
 std::vector< std::vector< Index > > v_allow;

 std::vector< std::uint64_t > v_r;   ///< the pairs reached by a pass
 std::vector< std::uint64_t > v_me;  ///< the mutexes

 bool f_ok = false;      ///< whether v_me holds mutexes
 bool f_skip = false;    ///< whether the task has conditional effects
 std::vector< Index > v_dead;  ///< the dead operators
 Index f_unr = 0;        ///< the facts in no relevant state
 Index f_nmutex = 0;     ///< the mutexes of two variables
 Index f_passes = 0;     ///< the passes completed

/*--------------------------------------------------------------------------*/

 };  // end( class( PlanningH2 ) )

/** @} end( group( PlanningMutexes_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningMutexes.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File PlanningMutexes.h -----------------------*/
/*--------------------------------------------------------------------------*/
