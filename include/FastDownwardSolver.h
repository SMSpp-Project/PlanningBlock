/*--------------------------------------------------------------------------*/
/*------------------------ File FastDownwardSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class FastDownwardSolver, the :Solver of a
 * PlanningBlock that runs the planner Fast Downward (or one built on it,
 * such as Scorpion) as an external program on the task.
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

#ifndef __FastDownwardSolver
 #define __FastDownwardSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PlanningBlock.h"
#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/** @defgroup FastDownwardSolver_CLASSES Classes in FastDownwardSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS FastDownwardSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/// the planner Fast Downward on a PlanningBlock, as an external program
/** A FastDownwardSolver writes the task of its PlanningBlock, as it is when
 * compute() is called, in the output.sas format [see
 * PlanningBlock::write_sas()], runs on it the driver of Fast Downward
 * (Helmert, JAIR 2006)
 *
 *     <strFDPython> <strFDDriver> --plan-file <dir>/sas_plan
 *                   --overall-time-limit <dblMaxTime>s <strFDOptions>
 *                   <dir>/output.sas --search <strFDSearch>
 *
 * with the files in a directory <dir> of its own, given by their absolute
 * paths. The driver is started as a process with these arguments, by the
 * runner of the core [see details/SMSppRunner.h] (since SMS++ 0.9.0), with
 * no shell in between and the null device as its standard input:
 * strFDSearch is one argument as it is, and strFDOptions (empty by default)
 * is split at white space into as many arguments, each passed as it is, so
 * that an option and its value are written separated by a space (e.g.,
 * "--log-level warning"), no quote is removed, and a character that a
 * shell would read (; | & > $ and the like) reaches the driver as part of
 * an argument. The driver stops itself at the time limit, and the group of
 * its processes is terminated 10 seconds after it, should it still run (by
 * SIGTERM, and SIGKILL one second later under POSIX); where the driver
 * cannot set a time limit, i.e., on Windows, it is run with none, and the
 * group is terminated at dblMaxTime. The
 * driver is strFDDriver, fast-downward.py found on the PATH by default
 * (tools/install_fast_downward.sh installs it there), and strFDPython is
 * the interpreter, looked for on the PATH, empty by default, the driver
 * being run by its first line (on Windows, say, it is python). It reads
 * back the plan that the planner writes (sas_plan), whose operators are
 * named o<o> by the index o of the PlanningBlock. The driver can be that
 * of any planner built on Fast Downward (e.g., Scorpion), and the search
 * any of its configurations: A* with LM-cut (Helmert and Domshlak, ICAPS
 * 2009), astar(lmcut()), by default.
 * Nothing is linked to the planner, which only has to be installed.
 *
 * The status comes from the messages that the search writes in its log,
 * the same on any system: kOK if a plan has been found, with get_ub() its
 * cost and, with intFDOptimal 1 (the default, right for an admissible
 * heuristic in A*), get_lb() the same; kInfeasible if the search has
 * proven that there is no plan; kStopTime if it has run out of time (or
 * has been terminated at it);
 * kError otherwise (memory, a wrong configuration, the driver
 * not found). The costs written are those of the operators times
 * dblFDScale (1 by default), which must give integers, and the values
 * returned are divided by it. get_var_solution() writes the plan into the
 * Variable of the structure of the PlanningBlock, if there is one [see
 * PlanningBlock::set_plan_solution()], and get_plan() returns it. With
 * intLogVerb > 0 the program and its arguments (each between brackets),
 * its return code and the output of the driver go to the log. */

class FastDownwardSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// the int parameters of the FastDownwardSolver
 enum int_par_type_FDS {
  intFDOptimal = intLastAlgPar ,  ///< 1 if the plan found is optimal
  intLastAlgParFDS                ///< first new int parameter of derived
  };

 /// the double parameters of the FastDownwardSolver
 enum dbl_par_type_FDS {
  dblFDScale = dblLastAlgPar ,    ///< the scale of the costs
  dblLastAlgParFDS                ///< first new double parameter of derived
  };

 /// the string parameters of the FastDownwardSolver
 enum str_par_type_FDS {
  strFDPython = strLastAlgPar ,  ///< the interpreter of the driver
  strFDDriver ,                  ///< the driver, fast-downward.py
  strFDSearch ,                  ///< the configuration of the search
  strFDOptions ,                 ///< other options of the driver, split
                                 ///< at white space, with no shell
  strLastAlgParFDS               ///< first new string parameter of derived
  };

/*------------------------ CONSTRUCTOR & DESTRUCTOR ------------------------*/
 /// constructor, does nothing
 FastDownwardSolver( void ) = default;

 /// destructor, does nothing
 ~FastDownwardSolver() override = default;

/*-------------------------- MANAGING THE Block ----------------------------*/
 /// sets the PlanningBlock, which must be one
 void set_Block( Block * block ) override;

/*-------------------- MANAGING THE PARAMETERS OF THE Solver ---------------*/

 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastAlgParFDS ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastAlgParFDS ) );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastAlgParFDS ) );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// runs the planner on the task [see the class comments]
 /** The PlanningBlock is read_lock()-ed for the whole call, unless the
  * identity of the Solver owns it already [see Block::is_owned_by()]:
  * kBlockLocked is returned if it cannot be. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/

 [[nodiscard]] OFValue get_lb( void ) override { return( f_lb ); }

 [[nodiscard]] OFValue get_ub( void ) override { return( f_ub ); }

 [[nodiscard]] bool has_var_solution( void ) override {
  return( ! v_plan.empty() || ( f_ub == 0 ) );
  }

 /// writes the plan into the Variable of the structure, if any
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the plan found by the last compute(), the indices of the operators
 [[nodiscard]] const std::vector< Block::Index > & get_plan( void ) const {
  return( v_plan );
  }

/*-------------------------- HANDLING Modification -------------------------*/
 /// none is kept: compute() reads the PlanningBlock as it is then
 void add_Modification( sp_Mod & mod ) override {}

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
 protected:

 PlanningBlock * f_pb = nullptr;  ///< the PlanningBlock

 double f_maxtime = Inf< double >();  ///< dblMaxTime
 int f_logverb = 0;               ///< intLogVerb
 int f_optimal = 1;               ///< intFDOptimal
 double f_scale = 1;              ///< dblFDScale
 std::string f_python;                           ///< strFDPython
 std::string f_driver = "fast-downward.py";      ///< strFDDriver
 std::string f_search = "astar(lmcut())";        ///< strFDSearch
 std::string f_options;                          ///< strFDOptions

 std::vector< Block::Index > v_plan;     ///< the plan found
 OFValue f_lb = -Inf< OFValue >();       ///< the lower bound
 OFValue f_ub = Inf< OFValue >();        ///< the cost of the plan

/*------------------------ PRIVATE PART OF THE CLASS -----------------------*/
 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( FastDownwardSolver ) )

/** @} end( group( FastDownwardSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* FastDownwardSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File FastDownwardSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
