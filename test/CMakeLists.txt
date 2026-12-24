# --------------------------------------------------------------------------- #
#    CMake file for PlanningBlock/test                                        #
#                                                                             #
#    In this file we define the unit tests for this library.                  #
#    Tests that should be supported by ctest executable must be added         #
#    with the add_test() command.                                             #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

# The classes of the modules register themselves in the factories from
# static objects, which nothing here names: a shared library is kept by
# what its module asks of the linker, while an archive has to be taken
# whole [see SMSppModule.cmake of SMS++].
smspp_keep_modules()

# ----- PlanningBlock_unit_test --------------------------------------------- #

add_executable(${modName}_unit_test test.cpp test_relaxations.cpp)
target_link_libraries(${modName}_unit_test PRIVATE ${modNamespace}::${modName})

# The relaxations are solved by a HiGHSMILPSolver when the build has one;
# MILPSolver comes after this module in the umbrella, hence the option is
# looked at as well as the target. The module alone has none, and the
# tester then skips them [see test_relaxations.cpp].
if (TARGET SMS++::MILPSolver OR BUILD_MILPSolver)
    target_link_libraries(${modName}_unit_test PRIVATE SMS++::MILPSolver)
endif ()

smspp_copy_runtime(${modName}_unit_test)

# the driver of Fast Downward, if it is installed, for FastDownwardSolver,
# with the interpreter that runs it (Windows does not run a script by its
# first line), both written as string parameters into the BlockSolverConfig
# that the test reads [see FDBSCfg.txt.in]; with no driver the test is given
# none, and leaves FastDownwardSolver out
find_program(FAST_DOWNWARD_DRIVER NAMES fast-downward.py fast-downward)
find_package(Python3 COMPONENTS Interpreter QUIET)
set(FD_BSCFG "")
if (FAST_DOWNWARD_DRIVER)
    set(FD_NSTR 1)
    set(FD_STRS "strFDDriver  ${FAST_DOWNWARD_DRIVER}")
    if (Python3_Interpreter_FOUND)
        set(FD_NSTR 2)
        string(APPEND FD_STRS "\nstrFDPython  ${Python3_EXECUTABLE}")
    endif ()
    math(EXPR FD_NSTR_BLIND "${FD_NSTR} + 1")
    configure_file(FDBSCfg.txt.in FDBSCfg.txt @ONLY)
    set(FD_BSCFG ${CMAKE_CURRENT_BINARY_DIR}/FDBSCfg.txt)
endif ()
add_test(NAME ${modName}_unit_test
         COMMAND ${modName}_unit_test ${FD_BSCFG}
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# The label lets the module CI select exactly the tests exercising this
# module with `ctest -L <module>` (see tests/cmake/TestLabels.cmake in the
# umbrella for the system-tests counterpart).
set_tests_properties(${modName}_unit_test PROPERTIES LABELS "${modName}")

# --------------------------------------------------------------------------- #
