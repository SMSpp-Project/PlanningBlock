/*--------------------------------------------------------------------------*/
/*------------------------- File PlanningSASTask.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningSASTask, the compact form of the task
 * of a PlanningBlock that a search over its states reads: the states packed
 * in words of bits, the successor generator, the goal test and the strong
 * stubborn sets of a state; and for the class PlanningFactLandmarks, the
 * fact landmarks of such a task.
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

#ifndef __PlanningSASTask
 #define __PlanningSASTask
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

#include "PlanningBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/** @defgroup PlanningSASTask_CLASSES Classes in PlanningSASTask.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS PlanningSASTask --------------------------*/
/*--------------------------------------------------------------------------*/
/// the task of a PlanningBlock in the compact form of a search
/** A PlanningSASTask is the SAS+ task of a PlanningBlock as it is when the
 * PlanningSASTask is constructed (initial state, goal, available
 * operators), in the form that a search over its states reads; it is not
 * told the later changes of the PlanningBlock. Its operators are the
 * available ones, renumbered from 0 [see pb_operator()]: the precondition
 * pre( o ) of the operator o is the set of the facts \f$ v = d \f$ of its
 * prevail conditions and of the values its effects require, eff( o ) that
 * of the values its unconditional effects give, and an operator whose
 * conditions ask two values of a variable, which never applies, is left
 * out. A conditional effect [see PlanningBlock] whose conditions all are in
 * pre( o ) is unconditional, one with a condition that disagrees with
 * pre( o ) is left out, and the others keep the conditions that pre( o )
 * does not imply; for each variable, the effects before the last
 * unconditional one on it are left out, so that eff( o ) has one value per
 * variable and the conditional effects on it come after, in the order of
 * the PlanningBlock, the last that fires winning: applying eff( o ) first
 * and then the conditional effects in their order, as a
 * ConditionalFactoredDomain of PBeFS does, gives the successor of the
 * PlanningBlock, an effect overridden by a later unconditional one being
 * the one left out.
 *
 * A state is packed in words() words of 64 bits, each variable v in a
 * field of \f$ \lceil \log_2 | D_v | \rceil \f$ bits of one word (none if
 * \f$ | D_v | = 1 \f$), the fields placed by decreasing width in the first
 * word where they fit: the functions on the states take a pointer to its
 * first word, and those that write one take it already sized.
 *
 * The operators applicable to a state are found by the successor generator
 * of Helmert (JAIR 2006, section 5.3.1): a decision tree whose inner nodes
 * test a variable, with a child for each of its values and one for the
 * operators that do not ask for it, and whose nodes hold the operators all
 * whose preconditions have been tested on the way from the root; the
 * variables are tested in their order, and a state visits only the nodes
 * that agree with it, so that the work grows with the applicable operators
 * and the depth of the tree rather than with the operators of the task.
 *
 * strong_stubborn_set() reduces the applicable operators of a state to
 * those of a strong stubborn set [see Wehrle and Helmert, ICAPS 2014],
 * computed from the facts as Röger, Helmert, Seipp and Sievers do (SoCS
 * 2020): an unsatisfied fact of the goal gives its achievers; an applicable
 * operator gives all those that interfere with it, applicable or not, i.e.,
 * the consumers of the current value of a variable that it changes (those
 * it disables), the achievers of the other values of a variable it sets
 * (those that conflict with it) and of the values of a variable it asks
 * other than the one asked (those that disable it), since one that does
 * not apply in the state may apply along a plan before the applicable one,
 * and leaving it out may lose all the optimal plans; an operator that does
 * not apply gives the achievers of one of its unsatisfied preconditions,
 * one whose achievers are already in the set if there is one, the first in
 * the order of the variables otherwise. Each fact gives its achievers, or its
 * consumers, once per state. A search that expands only the operators of
 * the set of each state keeps an optimal plan.
 *
 * With conditional effects, apply() tests the conditions of the
 * conditional effects of o on the words of the state before o (by masks,
 * as the goal), and then writes the unconditional effects and those that
 * fire; strong_stubborn_set() does not prune, since its interference
 * assumes that an operator changes only the variables of eff( o ).
 *
 * With axioms [see PlanningBlock], the states are the extended ones: the
 * derived variables have their fields after those of the primary ones,
 * and, being a function of them, keep the hashing and the comparison of
 * all the words correct. apply() and initial_state() evaluate the axioms
 * after the effects, on the words, layer by layer by the counters of the
 * Horn forward chaining of Dowling and Gallier (J. Logic Programming
 * 1984): each rule of the layer counts the facts of its body that do not
 * hold, those whose counter is 0 fire, and setting a derived variable
 * decreases the counters of the rules of the layer that ask its new value,
 * so that a layer costs time linear in the size of its rules. The
 * successor generator and is_goal() test the derived facts as the others,
 * and strong_stubborn_set() does not prune, an operator changing the
 * derived facts that its effects support.
 *
 * The PlanningSASTask also reads as a factored description of the task:
 * num_variables(), range(), num_operators(), operator_cost(),
 * preconditions(), effects(), for_each_precondition(), for_each_effect(),
 * for_each_goal_fact(), operator_name() and values() are the members that
 * a search domain over it passes on to the abstractions, with
 * has_conditional_effects() and for_each_conditional_effect() for the
 * conditional effects; relaxed_effects() gives eff( o ) and the values of
 * the conditional effects of o, i.e., the effects of the relaxation that
 * drops their conditions. With axioms, the derived facts are left out of
 * preconditions(), for_each_precondition() and for_each_goal_fact(), which
 * gives a relaxation of the task, and kept in the conditions of the
 * conditional effects, which have_derived_conditions() tells. All the
 * const members may be called by many threads at once. */

class PlanningSASTask
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// a word of a packed state
 using Word = std::uint64_t;

 /// a fact v = d
 struct Fact {
  std::uint32_t var;    ///< the variable v
  std::uint32_t value;  ///< its value d
  };

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor: the task of pb as it is now
 explicit PlanningSASTask( const PlanningBlock & pb );

 /// destructor, does nothing
 ~PlanningSASTask() = default;

/*------------------------- THE FACTORED DESCRIPTION -----------------------*/

 /// the number of variables
 [[nodiscard]] std::size_t num_variables( void ) const {
  return( v_range.size() );
  }

 /// the number of values of the variable v
 [[nodiscard]] std::size_t range( std::uint32_t v ) const {
  return( v_range[ v ] );
  }

 /// the number of operators, those available in the PlanningBlock
 [[nodiscard]] std::size_t num_operators( void ) const {
  return( v_cost.size() );
  }

 /// the index in the PlanningBlock of the operator o
 [[nodiscard]] Block::Index pb_operator( std::uint32_t o ) const {
  return( v_pbop[ o ] );
  }

 /// the cost of the operator o
 [[nodiscard]] double operator_cost( std::uint32_t o ) const {
  return( v_cost[ o ] );
  }

 /// true if every operator has an integer cost
 [[nodiscard]] bool integer_costs( void ) const { return( f_integer ); }

 /// the largest cost of an operator, 0 if there is none
 [[nodiscard]] double max_cost( void ) const { return( f_maxcost ); }

 /// the precondition of the operator o, by increasing variable, without
 /// the derived facts
 [[nodiscard]] std::span< const Fact > preconditions( std::uint32_t o )
  const {
  return( std::span< const Fact >( v_pre.data() + v_prebeg[ o ] ,
				   v_prebeg[ o + 1 ] - v_prebeg[ o ] ) );
  }

 /// the unconditional effects of the operator o, by increasing variable
 [[nodiscard]] std::span< const Fact > effects( std::uint32_t o ) const {
  return( std::span< const Fact >( v_eff.data() + v_effbeg[ o ] ,
				   v_effbeg[ o + 1 ] - v_effbeg[ o ] ) );
  }

 /// the effects of the operator o with the conditions dropped, those
 /// unconditional and the values of the conditional ones, by increasing
 /// variable and value
 [[nodiscard]] std::span< const Fact > relaxed_effects( std::uint32_t o )
  const {
  return( std::span< const Fact >( v_reff.data() + v_reffbeg[ o ] ,
				   v_reffbeg[ o + 1 ] - v_reffbeg[ o ] ) );
  }

 /// true if some operator has a conditional effect
 [[nodiscard]] bool has_conditional_effects( void ) const {
  return( f_condeff );
  }

 /// true if some variable is derived
 [[nodiscard]] bool has_axioms( void ) const { return( f_axioms ); }

 /// true if the variable v is derived
 [[nodiscard]] bool is_derived( std::uint32_t v ) const {
  return( f_axioms && v_isder[ v ] );
  }

 /// true if a condition of some conditional effect asks a derived variable
 [[nodiscard]] bool have_derived_conditions( void ) const {
  return( f_dcond );
  }

 /// calls f( v , d , c ) for each conditional effect of o, setting v to d
 /// if the state satisfies the facts of the span c, in their order
 template< class F >
 void for_each_conditional_effect( std::uint32_t o , F && f ) const {
  if( ! f_condeff )
   return;
  for( auto k = v_cebeg[ o ] ; k < v_cebeg[ o + 1 ] ; ++k ) {
   const auto & c = v_ceff[ k ];
   f( c.f_eff.var , c.f_eff.value ,
      std::span< const Fact >( v_cond.data() + c.f_cbeg ,
			       c.f_cend - c.f_cbeg ) );
   }
  }

 /// calls f( v , d ) for each fact of the precondition of o
 template< class F >
 void for_each_precondition( std::uint32_t o , F && f ) const {
  for( const auto & x : preconditions( o ) )
   f( x.var , x.value );
  }

 /// calls f( v , d ) for each fact of the effects of o
 template< class F >
 void for_each_effect( std::uint32_t o , F && f ) const {
  for( const auto & x : effects( o ) )
   f( x.var , x.value );
  }

 /// calls f( v , d ) for each fact of the goal, the derived ones left out
 template< class F >
 void for_each_goal_fact( F && f ) const {
  for( const auto & x : v_goal )
   f( x.var , x.value );
  }

 /// the name of the operator o in the PlanningBlock
 [[nodiscard]] std::string_view operator_name( std::uint32_t o ) const {
  return( f_pb.get_Op( v_pbop[ o ] ).f_name );
  }

/*------------------------------ THE STATES --------------------------------*/

 /// the number of words of a packed state
 [[nodiscard]] std::size_t words( void ) const { return( f_words ); }

 /// writes into s the state x, one value per variable
 void pack( const std::vector< Block::Index > & x , Word * s ) const;

 /// writes into x the values of the state s, one per variable
 void unpack( const Word * s , std::vector< Block::Index > & x ) const;

 /// writes into x the values of the state s, x having num_variables()
 /// entries
 void values( const Word * s , std::span< std::uint32_t > x ) const;

 /// the initial state, packed into s, extended with axioms
 void initial_state( Word * s ) const {
  pack( f_pb.get_Init() , s );
  if( f_axioms )
   evaluate( s );
  }

 /// the value of the variable v in the state s
 [[nodiscard]] std::uint32_t value( const Word * s , std::uint32_t v )
  const {
  const auto & f = v_field[ v ];
  return( std::uint32_t( ( s[ f.word ] >> f.shift ) & f.mask ) );
  }

 /// true if the state s agrees with the goal, derived facts included
 [[nodiscard]] bool is_goal( const Word * s ) const {
  for( const auto & g : v_goalw )
   if( ( s[ g.word ] & g.mask ) != g.bits )
    return( false );
  return( true );
  }

 /// applies the operator o to the state s, in place, with no check, and
 /// then the axioms
 void apply( std::uint32_t o , Word * s ) const {
  if( f_condeff && ( v_cebeg[ o ] < v_cebeg[ o + 1 ] ) )
   apply_conditional( o , s );
  else
   for( auto k = v_effwbeg[ o ] ; k < v_effwbeg[ o + 1 ] ; ++k ) {
    const auto & e = v_effw[ k ];
    s[ e.word ] = ( s[ e.word ] & ~e.mask ) | e.bits;
    }
  if( f_axioms )
   evaluate( s );
  }

 /// a 64-bit hash of the state s
 [[nodiscard]] std::uint64_t hash( const Word * s ) const {
  std::uint64_t h = 0x9e3779b97f4a7c15ULL;
  for( std::size_t i = 0 ; i < f_words ; ++i ) {
   h ^= s[ i ] + 0x9e3779b97f4a7c15ULL + ( h << 6 ) + ( h >> 2 );
   h *= 0xbf58476d1ce4e5b9ULL;
   }
  h ^= h >> 31;
  h *= 0x94d049bb133111ebULL;
  return( h ^ ( h >> 29 ) );
  }

/*------------------------- THE APPLICABLE OPERATORS -----------------------*/

 /// writes into ops the operators applicable to the state s, by
 /// increasing index
 void applicable( const Word * s , std::vector< std::uint32_t > & ops )
  const;

 /// reduces ops, the operators applicable to the state s by increasing
 /// index, to those of a strong stubborn set of s [see the class
 /// comments], keeping their order; s must not be a goal. With conditional
 /// effects or axioms ops is left as it is
 void strong_stubborn_set( const Word * s ,
			   std::vector< std::uint32_t > & ops ) const;

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
 private:

 /// the field of a variable in a packed state
 struct Field {
  std::uint32_t word;   ///< the word
  std::uint32_t shift;  ///< the position of its lowest bit
  Word mask;            ///< the mask of the field, after the shift
  };

 /// the bits of some fields of a word: those under mask, equal to bits
 struct WordBits {
  std::uint32_t word;   ///< the word
  Word mask;            ///< the bits of the fields
  Word bits;            ///< their values
  };

 /// a node of the successor generator: the operators v_genop[ f_opbeg ,
 /// f_opend ), and with f_var < kNone the variable tested, the children of
 /// its values in v_genchild[ f_child , f_child + | D_v | ) and that of the
 /// operators that do not ask for it in f_dontcare
 struct GenNode {
  std::uint32_t f_var;
  std::uint32_t f_child;
  std::uint32_t f_dontcare;
  std::uint32_t f_opbeg;
  std::uint32_t f_opend;
  };

 static constexpr std::uint32_t kNone = 0xFFFFFFFF;  ///< no node, variable

 /// a conditional effect: the fact it gives, written by f_w, if the state
 /// before the operator satisfies the facts v_cond[ f_cbeg , f_cend ), i.e.,
 /// the words v_condw[ f_wbeg , f_wend )
 struct CondEffect {
  Fact f_eff;
  WordBits f_w;
  std::uint32_t f_cbeg;
  std::uint32_t f_cend;
  std::uint32_t f_wbeg;
  std::uint32_t f_wend;
  };

 /// apply() of an operator with conditional effects
 void apply_conditional( std::uint32_t o , Word * s ) const;

 /// a rule: the field of its head, with its value, and its body, the
 /// facts v_rbody[ f_bbeg , f_bend )
 struct Rule {
  WordBits f_head;
  Fact f_fact;
  std::uint32_t f_bbeg;
  std::uint32_t f_bend;
  };

 /// the derived variables of s set to their values in the extended state
 void evaluate( Word * s ) const;

 /// the precondition of o that the successor generator tests, derived
 /// facts included
 [[nodiscard]] const Fact * gen_pre( std::uint32_t o ) const {
  return( f_axioms ? v_gpre.data() + v_gprebeg[ o ]
	           : v_pre.data() + v_prebeg[ o ] );
  }

 /// the size of gen_pre( o )
 [[nodiscard]] std::uint32_t gen_pre_size( std::uint32_t o ) const {
  return( f_axioms ? v_gprebeg[ o + 1 ] - v_gprebeg[ o ]
	           : v_prebeg[ o + 1 ] - v_prebeg[ o ] );
  }

 /// the node of the generator of the operators in ops, the first
 /// v_genpos[ o ] preconditions of each o tested above it
 std::uint32_t build_node( std::vector< std::uint32_t > & ops );

 /// adds to ops the operators of the node n and of its children that agree
 /// with s
 void visit( std::uint32_t n , const Word * s ,
	     std::vector< std::uint32_t > & ops ) const;

 /// the index of the fact v = d
 [[nodiscard]] std::uint32_t atom( std::uint32_t v , std::uint32_t d )
  const { return( v_atombeg[ v ] + d ); }

 const PlanningBlock & f_pb;               ///< the PlanningBlock

 std::vector< std::uint32_t > v_range;     ///< the ranges of the variables
 std::vector< Field > v_field;             ///< the fields of the variables
 std::size_t f_words = 0;                  ///< the words of a state

 std::vector< Block::Index > v_pbop;       ///< the indices of the operators
 std::vector< double > v_cost;             ///< the costs of the operators
 bool f_integer = true;                    ///< all the costs are integer
 double f_maxcost = 0;                     ///< the largest cost

 std::vector< Fact > v_pre;                ///< the preconditions
 std::vector< std::uint32_t > v_prebeg;    ///< where those of o start
 std::vector< Fact > v_eff;                ///< the effects
 std::vector< std::uint32_t > v_effbeg;    ///< where those of o start
 std::vector< WordBits > v_effw;           ///< the effects, by word
 std::vector< std::uint32_t > v_effwbeg;   ///< where those of o start
 std::vector< Fact > v_reff;               ///< the relaxed effects
 std::vector< std::uint32_t > v_reffbeg;   ///< where those of o start

 bool f_condeff = false;                   ///< some effect is conditional
 std::vector< CondEffect > v_ceff;         ///< the conditional effects
 std::vector< std::uint32_t > v_cebeg;     ///< where those of o start
 std::vector< Fact > v_cond;               ///< their conditions
 std::vector< WordBits > v_condw;          ///< the same, by word

 std::vector< Fact > v_goal;               ///< the goal, primary facts
 std::vector< WordBits > v_goalw;          ///< the goal, by word, all

 bool f_axioms = false;                    ///< some variable is derived
 bool f_dcond = false;                     ///< a condition is derived
 std::vector< char > v_isder;              ///< whether each is derived
 std::vector< Fact > v_gpre;               ///< the preconditions, all
 std::vector< std::uint32_t > v_gprebeg;   ///< where those of o start
 std::vector< WordBits > v_dreset;         ///< the defaults, by word
 std::vector< Rule > v_rule;               ///< the rules, by layer
 std::vector< std::uint32_t > v_rlaybeg;   ///< where those of a layer start
 std::vector< Fact > v_rbody;              ///< their bodies
 std::vector< std::uint32_t > v_watchbeg;  ///< the rules of the same layer
 std::vector< std::uint32_t > v_watch;     ///< that ask a fact a, from
                                           ///< v_watch[ v_watchbeg[ a ] ]

 std::vector< GenNode > v_gen;             ///< the successor generator
 std::vector< std::uint32_t > v_genchild;  ///< the children of its nodes
 std::vector< std::uint32_t > v_genop;     ///< the operators of its nodes
 std::vector< std::uint32_t > v_genpos;    ///< the build: the preconditions
                                           ///< tested of each operator

 std::vector< std::uint32_t > v_atombeg;   ///< the first fact of a variable
 std::vector< std::uint32_t > v_achbeg;    ///< the achievers of a fact,
 std::vector< std::uint32_t > v_ach;       ///< v_ach[ v_achbeg[ a ] , ... )
 std::vector< std::uint32_t > v_conbeg;    ///< the consumers of a fact,
 std::vector< std::uint32_t > v_con;       ///< v_con[ v_conbeg[ a ] , ... )

 };  // end( class( PlanningSASTask ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS PlanningFactLandmarks -----------------------*/
/*--------------------------------------------------------------------------*/
/// the fact landmarks of a PlanningSASTask, by h^m with m = 1
/** A fact landmark is a fact \f$ v = d \f$ that is true in some state of
 * every plan. The landmarks are those of h^m with m = 1 (Keyder, Richter
 * and Helmert, ECAI 2010), computed on the delete relaxation of the task
 * as the greatest fixed point of
 *
 * \f[
 *   LM( p ) = \{ p \} \cup \bigcap_{o : p \in eff( o )}
 *             \bigcup_{q \in pre( o )} LM( q ) ,
 * \f]
 *
 * with \f$ LM( p ) = \{ p \} \f$ for the facts p of the initial state
 * \f$ s_0 \f$, over the operators o whose preconditions are reached by
 * the relaxed exploration from \f$ s_0 \f$; the landmarks of the task are
 * the union of \f$ LM( g ) \f$ over the facts g of its goal. If some
 * fact of the goal is not reached, the task has no plan, solvable() is
 * false and there are no landmarks.
 *
 * The orderings are those that the sets give at no further cost: l before
 * l' if l is in LM( l' ) and l' is not true in s0, i.e., l is true before
 * l' is first true in every plan; the ordering is necessary if moreover l
 * is in the precondition of every reached operator that achieves l', i.e.,
 * l is true right before l' is achieved. layer() is the step at which the
 * relaxed exploration reaches a fact, 0 for those of s0, and
 * possibly_before() the facts that it reaches with no operator that
 * achieves a given fact, i.e., those that may be true before that fact is
 * first true (Seipp and Helmert, JAIR 2018). The effects of an operator
 * are its relaxed effects [see PlanningSASTask::relaxed_effects()], i.e.,
 * a conditional effect gives its fact whatever its conditions: a plan of
 * the task is one of this relaxation, whose landmarks are thus landmarks of
 * the task. possibly_before( l ) leaves out only the operators that give l
 * by an unconditional effect, those that give it by a conditional one
 * being kept without l, since they may be applied where their conditions
 * fail. */

class PlanningFactLandmarks
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// a fact v = d
 using Fact = PlanningSASTask::Fact;

 /// an ordering of two landmarks, by their indices in landmarks()
 struct Ordering {
  std::uint32_t first;   ///< the landmark true before
  std::uint32_t second;  ///< the landmark true after
  bool necessary;        ///< first is true right before second is achieved
  };

 /// the layer of a fact that the relaxed exploration does not reach
 static constexpr std::uint32_t kUnreached = 0xFFFFFFFF;

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor: the landmarks of task
 explicit PlanningFactLandmarks( const PlanningSASTask & task );

 /// destructor, does nothing
 ~PlanningFactLandmarks() = default;

/*-------------------------- READING THE LANDMARKS -------------------------*/

 /// false if some fact of the goal is not reached in the relaxed task
 [[nodiscard]] bool solvable( void ) const { return( f_solvable ); }

 /// the landmarks, by increasing variable and value
 [[nodiscard]] const std::vector< Fact > & landmarks( void ) const {
  return( v_lm );
  }

 /// true if the landmark i is true in the initial state
 [[nodiscard]] bool initially_true( std::size_t i ) const {
  return( v_layer[ atom( v_lm[ i ] ) ] == 0 );
  }

 /// the layer of the fact f in the relaxed exploration, kUnreached if it
 /// is not reached
 [[nodiscard]] std::uint32_t layer( Fact f ) const {
  return( v_layer[ atom( f ) ] );
  }

 /// the orderings of the landmarks
 [[nodiscard]] const std::vector< Ordering > & orderings( void ) const {
  return( v_ord );
  }

 /// the facts that the relaxed exploration of task, the task of the
 /// constructor, reaches from s0 with no operator that achieves l: the
 /// entry d of the row v is 1 if the fact v = d is one of them
 [[nodiscard]] std::vector< std::vector< char > > possibly_before(
				const PlanningSASTask & task , Fact l ) const;

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
 private:

 /// the index of the fact f
 [[nodiscard]] std::uint32_t atom( Fact f ) const {
  return( v_atombeg[ f.var ] + f.value );
  }

 std::vector< std::uint32_t > v_atombeg;   ///< the first fact of a variable
 std::vector< std::uint32_t > v_layer;     ///< the layer of each fact
 std::vector< std::uint32_t > v_init;      ///< the initial state
 std::vector< Fact > v_lm;                 ///< the landmarks
 std::vector< Ordering > v_ord;            ///< their orderings
 bool f_solvable = true;                   ///< the goal is reached

 };  // end( class( PlanningFactLandmarks ) )

/** @} end( group( PlanningSASTask_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningSASTask.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File PlanningSASTask.h -----------------------*/
/*--------------------------------------------------------------------------*/
