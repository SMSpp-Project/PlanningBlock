/*--------------------------------------------------------------------------*/
/*------------------------ File PlanningLandmarks.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class PlanningLMCut, the LM-cut heuristic of a
 * classical planning task held by a PlanningBlock, which gives both the
 * value of the heuristic in a state and the disjunctive action landmarks
 * (the cuts) with their costs.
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

#ifndef __PlanningLandmarks
 #define __PlanningLandmarks
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PlanningBlock.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup PlanningLandmarks_CLASSES Classes in PlanningLandmarks.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS PlanningLMCut ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the LM-cut heuristic of the task of a PlanningBlock, with its landmarks
/** The PlanningLMCut class computes the LM-cut heuristic of Helmert and
 * Domshlak (ICAPS 2009) of the task \f$ \Pi = ( V , O , s_0 , G , c ) \f$
 * of a PlanningBlock in any state \f$ s \f$. The facts are the pairs
 * \f$ ( v , d ) \f$; the preconditions of operator \f$ o \f$ are its
 * prevail conditions and the values its effects require, \f$ pre( o ) \f$,
 * and its add effects, \f$ add( o ) \f$, the new values of the effects that
 * change something, the others being prevail conditions [see
 * PlanningBlock]. In the delete relaxation, with the costs \f$ c' \f$
 * (initially \f$ c \f$), \f$ h^{max} \f$ is
 * \f[
 *  h^{max}( p ) = 0 \;\; \mbox{if} \; p \in s \;\; , \quad
 *  h^{max}( p ) = \min_{ o : p \in add( o ) } \big( c'( o ) +
 *                 \max_{ q \in pre( o ) } h^{max}( q ) \big)
 * \f]
 * and \f$ h^{max}( G ) = \max_{ q \in G } h^{max}( q ) \f$. While
 * \f$ h^{max}( G ) > 0 \f$, each round takes a precondition choice
 * function \f$ pcf( o ) \in \arg\max_{ q \in pre( o ) } h^{max}( q ) \f$,
 * the justification graph with an arc \f$ pcf( o ) \to p \f$ of label
 * \f$ o \f$ for each \f$ p \in add( o ) \f$, the goal zone \f$ V^* \f$ of
 * the facts from which \f$ G \f$ is reached by arcs of zero cost, and the
 * facts \f$ V^0 \f$ reached from \f$ s \f$ without entering \f$ V^* \f$; the
 * labels of the arcs from \f$ V^0 \f$ into \f$ V^* \f$ form the cut
 * \f$ L \f$, a disjunctive action landmark (every plan from \f$ s \f$ has
 * some operator of \f$ L \f$), all of positive cost. The round adds
 * \f$ m = \min_{ o \in L } c'( o ) \f$ to the heuristic and subtracts it
 * from the cost of each operator of \f$ L \f$. The value is admissible, and
 * \f$ +\infty \f$ when the goal is not reachable in the relaxation (a dead
 * end); operators of zero cost are allowed, and never belong to a cut.
 *
 * With conditional effects [see PlanningBlock], the conditions are
 * dropped: \f$ add( o ) \f$ has the new values of all the effects of
 * \f$ o \f$, conditional ones included, and \f$ pre( o ) \f$ does not
 * have their conditions. A plan of the task is a relaxed plan of this
 * relaxation, so that each cut is still a disjunctive action landmark of
 * the task and the value is at most \f$ h^+ \f$, hence admissible (the
 * version of R\"oger, Pommerening and Helmert, ECAI 2014, with the
 * conditions in the justification graph, is stronger).
 *
 * With axioms [see PlanningBlock], each rule \f$ ( B_r , w_r , q_r ) \f$
 * is a relaxed operator of cost 0 with the precondition \f$ B_r \f$ and
 * the add effect \f$ w_r = q_r \f$, and a fact of a derived variable at
 * its default is taken as true, i.e., left out of the preconditions of
 * the operators and of the rules and of the goal. The derived facts that
 * the operators and the goal ask are then reached through the rules,
 * which, of cost 0, are never in a cut; a plan of the task, with the
 * rules that derive the facts it uses, is a relaxed plan of this
 * relaxation, so that the cuts are still disjunctive action landmarks of
 * the task and the value is admissible.
 *
 * \f$ h^{max} \f$ is computed by a generalized Dijkstra algorithm over a
 * binary heap, the last precondition of an operator to be reached being
 * its \f$ pcf \f$; after each cut it is updated incrementally, since the
 * costs only decrease: the new values are propagated from the add effects
 * of the operators of the cut, the \f$ pcf \f$ of an operator being
 * recomputed only when its own precondition decreases.
 *
 * The PlanningLMCut reads the preconditions and the effects of the
 * operators of the PlanningBlock when it is constructed, and their costs,
 * their availability (the disabled operators are left out) and the goal at
 * each compute(); hence it has to be constructed again if a new task is
 * loaded into the PlanningBlock, and it must not outlive it. */

class PlanningLMCut
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 using Index = Block::Index;  ///< the indices of variables and operators

 /// a disjunctive action landmark: the operators of a cut and its cost
 struct Landmark {
  std::vector< Index > f_ops;  ///< the operators, ordered by index
  double f_cost;               ///< the cost the round of the cut took
  };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: reads the preconditions and the effects of the operators
 explicit PlanningLMCut( const PlanningBlock & pb );

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER METHODS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the LM-cut heuristic in the state \p s, and possibly its landmarks
 /** Returns the LM-cut heuristic in the state \p s (one value per variable)
  * with the current costs, availability and goal of the PlanningBlock,
  * \f$ +\infty \f$ if the goal is not reachable in the delete relaxation.
  * If \p lms is not nullptr, *lms is cleared and receives the cuts, one per
  * round, in the order they are found: their costs sum to the value. */

 double compute( const std::vector< Index > & s ,
		 std::vector< Landmark > * lms = nullptr );

/*--------------------------------------------------------------------------*/

 /// the number of facts, one per value of each variable
 [[nodiscard]] Index get_NFacts( void ) const { return( f_nf ); }

 /// the number of rounds of the last compute(), i.e., of its cuts
 [[nodiscard]] Index get_rounds( void ) const { return( f_rounds ); }

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the preconditions of operator o, the goal for the last one
 [[nodiscard]] const Index * pre_begin( Index o ) const {
  return( o < f_no ? v_pre.data() + v_pres[ o ] : v_goal.data() );
  }

 /// see pre_begin()
 [[nodiscard]] const Index * pre_end( Index o ) const {
  return( o < f_no ? v_pre.data() + v_pres[ o + 1 ]
	           : v_goal.data() + v_goal.size() );
  }

 /// the add effects of operator o, the goal fact for the last one
 [[nodiscard]] const Index * add_begin( Index o ) const {
  return( o < f_no ? v_add.data() + v_adds[ o ] : & f_gfact );
  }

 /// see add_begin()
 [[nodiscard]] const Index * add_end( Index o ) const {
  return( o < f_no ? v_add.data() + v_adds[ o + 1 ] : & f_gfact + 1 );
  }

 /// pushes fact p with value h on the heap
 void push( Index p , double h );

 /// h^max from scratch in the state s
 void full_hmax( const std::vector< Index > & s );

 /// the propagation of the decreases on the heap
 void propagate( void );

 /// fact p is reached with value h: the operators it may make reached
 void reach( Index p );

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 const PlanningBlock & f_pb;  ///< the PlanningBlock

 Index f_nops;   ///< the number of operators of the task
 Index f_no;     ///< the same plus the axioms, the goal one being f_no
 Index f_nf;     ///< the number of facts
 Index f_true;   ///< the fact true in every state, precondition of all
 Index f_gfact;  ///< the goal fact, added by the goal operator

 std::vector< Index > v_first;  ///< the first fact of each variable

 /// the preconditions of the operators, those of o from v_pres[ o ], each
 /// operator with f_true as well
 std::vector< Index > v_pre , v_pres;

 /// the add effects of the operators, those of o from v_adds[ o ]
 std::vector< Index > v_add , v_adds;

 /// the operators of which each fact is a precondition, those of p from
 /// v_precs[ p ], the goal operator left out
 std::vector< Index > v_prec , v_precs;

 /// the operators that add each fact, those of p from v_achs[ p ], the
 /// goal operator left out
 std::vector< Index > v_ach , v_achs;

 std::vector< Index > v_goal;   ///< the goal facts, in the last compute()
 std::vector< bool > v_isgoal;  ///< whether each fact is in the goal

 std::vector< double > v_cost;  ///< the remaining cost of each operator
 std::vector< double > v_h;     ///< h^max of each fact
 std::vector< Index > v_pcf;    ///< the pcf of each operator
 std::vector< Index > v_unsat;  ///< its preconditions not yet reached

 /// the heap of the facts by their h^max, with stale entries
 std::vector< std::pair< double , Index > > v_heap;

 std::vector< char > v_mark;  ///< the zone of each fact in a round
 std::vector< char > v_incut; ///< whether each operator is in the cut
 std::vector< Index > v_stack;  ///< the facts to visit

 Index f_rounds = 0;  ///< the rounds of the last compute()

/*--------------------------------------------------------------------------*/

 };  // end( class( PlanningLMCut ) )

/** @} end( group( PlanningLandmarks_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PlanningLandmarks.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningLandmarks.h ----------------------*/
/*--------------------------------------------------------------------------*/
