/*--------------------------------------------------------------------------*/
/*------------------------ File PlanningBlock.cppm -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Interface of the C++20 module smspp.planningblock, which exports every name
 * that the headers of PlanningBlock declare at namespace scope, together with
 * the modules it depends on; a translation unit can then write
 *
 *     import smspp.planningblock;
 *
 * in place of the #include of the headers. The macros (e.g., those of the
 * factory in SMSFactory.h) are not exported by a module, so a file that uses
 * them still includes the header that defines them.
 *
 * This file is written by SMS++/cmake/smspp_module_exports.py, which reads
 * the names from the AST of the headers: it is not to be edited by hand.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------- GLOBAL MODULE FRAGMENT -------------------------*/
/*--------------------------------------------------------------------------*/

module;

#include "FastDownwardSolver.h"
#include "PlanningLandmarks.h"
#include "PlanningMutexes.h"
#include "PlanningRelaxationSolver.h"
#include "PlanningSASTask.h"
#include "PlanningSearchSolver.h"

/*--------------------------------------------------------------------------*/
/*----------------------------- MODULE PURVIEW -----------------------------*/
/*--------------------------------------------------------------------------*/

export module smspp.planningblock;

export import smspp.mcfblock;

export namespace SMSpp_di_unipi_it {

 // FastDownwardSolver.h
 using SMSpp_di_unipi_it::FastDownwardSolver;

 // PlanningBlock.h
 using SMSpp_di_unipi_it::PlanningBlock;
 using SMSpp_di_unipi_it::PlanningBlockChange;
 using SMSpp_di_unipi_it::PlanningBlockMod;
 using SMSpp_di_unipi_it::PlanningBlockRngdMod;
 using SMSpp_di_unipi_it::PlanningBlockSbstMod;

 // PlanningLandmarks.h
 using SMSpp_di_unipi_it::PlanningLMCut;

 // PlanningMutexes.h
 using SMSpp_di_unipi_it::PlanningH2;

 // PlanningRelaxationSolver.h
 using SMSpp_di_unipi_it::PlanningRelaxationSolver;
 using SMSpp_di_unipi_it::PlanningStepChange;

 // PlanningSASTask.h
 using SMSpp_di_unipi_it::PlanningFactLandmarks;
 using SMSpp_di_unipi_it::PlanningSASTask;

 // PlanningSearchSolver.h
 using SMSpp_di_unipi_it::PlanningSearchSolver;
}

/*--------------------------------------------------------------------------*/
/*---------------------- End File PlanningBlock.cppm -----------------------*/
/*--------------------------------------------------------------------------*/
