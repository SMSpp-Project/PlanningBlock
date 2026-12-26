# --------------------------------------------------------------------------- #
#    Main CMake file for SMS++ PlanningBlock                                  #
#                                                                             #
#    This file allows one to build the library using CMake.                   #
#    To do so, you can use the following commands:                            #
#                                                                             #
#        $ cmake -S <source-path> -B <build-path>                             #
#        $ cmake --build <build-path>                                         #
#                                                                             #
#    The following command also installs the library in the system:           #
#                                                                             #
#        $ cmake --build <build-path> --target install                        #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
cmake_minimum_required(VERSION 3.24)
cmake_policy(VERSION 3.15)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/DeriveVersion.cmake)
smspp_derive_version(SMSPP_MODULE_VERSION)

project(PlanningBlock
        VERSION ${SMSPP_MODULE_VERSION}
        DESCRIPTION "SMS++ Block for classical planning tasks in the finite-domain representation, with flow structures for decomposition"
        HOMEPAGE_URL https://gitlab.com/smspp/planningblock
        LANGUAGES C CXX)

# These variables make the code harder to read but easier to change.
set(modName ${PROJECT_NAME})

# C-safe form of modName for the preprocessor macros in <modName>Config.h
string(MAKE_C_IDENTIFIER "${modName}" modMacro)
set(modNamespace "SMS++")

# Find out if it's being called by the umbrella.
get_directory_property(hasParent PARENT_DIRECTORY)

# This adds the cmake directory to the module search paths,
# allowing us to use our modules.
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# ----- Settings ------------------------------------------------------------ #
# Sets the default build type (if none was specified).
# See: https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html
include(BuildType)

# ----- Requirements -------------------------------------------------------- #
# If it's not being called by the umbrella, we need to
# look for the system-installed libraries.
if (NOT hasParent)
    find_package(SMS++ REQUIRED)
    find_package(MCFBlock REQUIRED)
endif ()

# PBeFS, whose A* and HDA* PlanningSearchSolver runs, and ADS, on which its
# parallel searches run: only their headers are used, so nothing of them is
# linked, nor needed by whoever finds the module [see cmake/PBeFS.cmake]
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/PBeFS.cmake)
pb_fetch_pbefs()

# FastDownwardSolver runs the driver of the planner by Boost.Process 1,
# header-only, which takes its paths from the std::filesystem from Boost 1.80
# on, where BOOST_PROCESS_USE_STD_FS selects it (boost/process/filesystem.hpp
# is there only from 1.80), and from the compiled Boost.Filesystem before:
# the floor of Boost is that of SMS++, and below 1.80 the library links
# Boost::filesystem [see src/FastDownwardSolver.cpp]
find_package(Boost 1.72 REQUIRED)
if ("${Boost_VERSION_MAJOR}.${Boost_VERSION_MINOR}" VERSION_LESS 1.80)
    find_package(Boost 1.72 OPTIONAL_COMPONENTS filesystem)
    if (NOT TARGET Boost::filesystem)
        message(FATAL_ERROR "PlanningBlock: Boost ${Boost_VERSION} needs its "
                "compiled Filesystem library for Boost.Process (e.g., the "
                "package libboost-filesystem-dev), which Boost 1.80 or later "
                "does not need")
    endif ()
    set(PLANNINGBLOCK_BOOST_FILESYSTEM ON)
    set(PLANNINGBLOCK_BOOST_PROCESS_LIB Boost::filesystem)
    set(PLANNINGBLOCK_BOOST_PROCESS_DEF)
else ()
    set(PLANNINGBLOCK_BOOST_FILESYSTEM OFF)
    set(PLANNINGBLOCK_BOOST_PROCESS_LIB)
    set(PLANNINGBLOCK_BOOST_PROCESS_DEF BOOST_PROCESS_USE_STD_FS)
endif ()

# ----- Compatibility shim for Boost.Process 1 ------------------------------ #
# The sources include Boost.Process 1 from boost/process/v1, where Boost has
# it from 1.86 on, in the namespace boost::process::v1. On an older Boost,
# which has it only at the top of boost/process, the configure step writes
# into the build tree, for each header there, one in boost/process/v1 that
# includes it and makes boost::process::v1 a name of boost::process [see
# shim/boost_process_v1.hpp.in]; the shim is not written, and an old one is
# removed, on a Boost that has boost/process/v1.
set(PLANNINGBLOCK_BOOST_SHIM_DIR ${CMAKE_CURRENT_BINARY_DIR}/boost-shim)
unset(_bp_dir CACHE)
find_path(_bp_dir boost/process.hpp
        PATHS ${Boost_INCLUDE_DIRS} NO_DEFAULT_PATH)
if (NOT _bp_dir)
    message(FATAL_ERROR "PlanningBlock: Boost.Process not found in "
            "${Boost_INCLUDE_DIRS}")
endif ()
if (NOT EXISTS ${_bp_dir}/boost/process/v1/child.hpp)
    file(GLOB _bp_hdrs RELATIVE ${_bp_dir}/boost/process
            ${_bp_dir}/boost/process/*.hpp)
    list(REMOVE_ITEM _bp_hdrs v2.hpp)
    foreach (hdr IN LISTS _bp_hdrs)
        configure_file(shim/boost_process_v1.hpp.in
                ${PLANNINGBLOCK_BOOST_SHIM_DIR}/boost/process/v1/${hdr} @ONLY)
    endforeach ()
    message(STATUS "PlanningBlock: Boost.Process 1 shimmed in "
            "${PLANNINGBLOCK_BOOST_SHIM_DIR}/boost/process/v1")
else ()
    file(REMOVE_RECURSE ${PLANNINGBLOCK_BOOST_SHIM_DIR})
endif ()
unset(_bp_dir CACHE)

# ----- Configuration header ------------------------------------------------ #
# This will generate a *Config.h header in the build directory.
configure_file(cmake/${modName}Config.h.in ${modName}Config.h)

# ----- RPATH --------------------------------------------------------------- #
# The installed libraries and executables look for the libraries of the same
# installation relative to their own location, so that the installed tree can
# be moved as a whole [see SMSppModule.cmake of SMS++].
include(GNUInstallDirs)
smspp_install_rpath()

# ----- Library ------------------------------------------------------------- #
# With the BUILD_SHARED_LIBS variable we can specify if the library will
# be STATIC or SHARED, so no reason to do it now.
add_library(${modName})
target_compile_features(${modName} PUBLIC cxx_std_20)

# The name of the shared library carries the version of its binary interface,
# which any minor release may change while the major version is 0, and then
# any major release.
if (PROJECT_VERSION_MAJOR EQUAL 0)
    set(soVersion ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR})
else ()
    set(soVersion ${PROJECT_VERSION_MAJOR})
endif ()
set_target_properties(${modName} PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${soVersion})

# The classes of the module register themselves in the factory from a static
# initialiser, and a linker that drops what looks unused takes the
# registration away with it: whoever links the target calls the function
# that forces the module in [see SMSppModule.cmake of SMS++].
smspp_keep_module(${modName})

# The objects of the module have more sections than a compiler allows by
# default where it has an option for more (e.g., /bigobj of MSVC)
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag(/bigobj PlanningBlock_BIGOBJ)
if (PlanningBlock_BIGOBJ)
    target_compile_options(${modName} PRIVATE /bigobj)
endif ()

# When adding source files with target_sources(), PRIVATE means that the files
# should only be added to this library, whereas PUBLIC means they should be
# added to this library and to any target that links to it.
# INTERFACE can be used for sources that should not be added to this library
# but should be added to anything that links to it.
# Note: do not GLOB files here.
target_sources(${modName} PRIVATE
        src/PlanningBlock.cpp
        src/PlanningLandmarks.cpp
        src/PlanningMutexes.cpp
        src/PlanningRelaxationSolver.cpp
        src/FastDownwardSolver.cpp
        src/PlanningSASTask.cpp
        src/PlanningSearchSolver.cpp)

# When using target_include_directories(), PUBLIC means that any targets
# that link to this target also need that include directory.
# Other options are PRIVATE (only affect the current target, not dependencies),
# and INTERFACE (only needed for dependencies).

# Different INSTALL_INTERFACE and BUILD_INTERFACE paths are used when
# generating the target import file (***Targets.cmake).
# This means that if a target finds this library in its build directory
# will look into the BUILD_INTERFACE path for its headers, if it finds it
# installed in the system will look into the INSTALL_INTERFACE path.
target_include_directories(
        ${modName} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
        $<INSTALL_INTERFACE:include/${modNamespace}>)

# When linking other targets to the library with target_link_libraries(),
# PRIVATE means that the libraries will be linked only to this library,
# PUBLIC means they will be linked also to the targets that depend on this
# library, INTERFACE means they will be linked only to the targets that depend
# on this library.
target_link_libraries(${modName} PUBLIC ${modNamespace}::SMS++
                                         ${modNamespace}::MCFBlock)
target_include_directories(${modName} SYSTEM PRIVATE
        ${pbefs_SOURCE_DIR}/include ${ads_SOURCE_DIR}/include)

# only the sources include Boost.Process, so the shim is not installed, and
# Boost.Filesystem is found again by the package configuration file
if (EXISTS ${PLANNINGBLOCK_BOOST_SHIM_DIR})
    target_include_directories(${modName} PRIVATE
            ${PLANNINGBLOCK_BOOST_SHIM_DIR})
endif ()
target_compile_definitions(${modName} PRIVATE
        ${PLANNINGBLOCK_BOOST_PROCESS_DEF})
target_link_libraries(${modName} PRIVATE ${PLANNINGBLOCK_BOOST_PROCESS_LIB})

# This alias is defined so that executables in this same project can use
# the library with this notation.
add_library(${modNamespace}::${modName} ALIAS ${modName})

# ----- C++20 module -------------------------------------------------------- #
# The module smspp.planningblock (src/PlanningBlock.cppm) exports the names of
# the headers and re-exports those of the modules it depends on; like the
# module smspp of the core, it is built when SMSpp_BUILD_MODULE is ON, which
# needs CMake 3.28 or later, the Ninja or Visual Studio generator and a
# compiler that scans the dependencies of the modules. The interface is written
# by cmake/smspp_module_exports.py of SMS++, to be run again whenever a header
# gains or loses a name. Where the generator or the compiler cannot build it,
# or a module it imports is not there, the option is turned off with a
# warning [see CheckModule.cmake of SMS++].
smspp_check_module(${modNamespace}::MCFBlock_module)
if (SMSpp_BUILD_MODULE)
    # the scan of the module dependencies, and $<LINK_ONLY> honoured also for
    # the target itself, which cmake_policy(VERSION 3.15) above leaves off
    cmake_policy(SET CMP0155 NEW)
    cmake_policy(SET CMP0131 NEW)

    add_library(${modName}_module)
    target_sources(${modName}_module PUBLIC
            FILE_SET CXX_MODULES
            BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/src
            FILES src/${modName}.cppm)
    target_compile_features(${modName}_module PUBLIC cxx_std_20)
    # the interface takes the include paths and the definitions of the
    # library, but not its compile options (e.g., the -fopenmp of a source,
    # which no header needs), so that it agrees with the module it imports;
    # the installed package takes them from the installed library, whose
    # target of this name is not there, and gives the include paths as -I
    # options, before which CMake puts no prefix of the package
    set(_inc $<TARGET_PROPERTY:${modName},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${modName},INTERFACE_COMPILE_DEFINITIONS>)
    target_include_directories(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_inc}>)
    target_compile_definitions(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_def}>)
    set(_lib ${modNamespace}::${modName})
    set(_inc $<TARGET_PROPERTY:${_lib},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${_lib},INTERFACE_COMPILE_DEFINITIONS>)
    target_compile_options(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:$<LIST:TRANSFORM,${_inc},PREPEND,-I>>)
    target_compile_definitions(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:${_def}>)
    unset(_lib)
    unset(_inc)
    unset(_def)
    target_link_libraries(${modName}_module PUBLIC $<LINK_ONLY:${modName}>
            ${modNamespace}::MCFBlock_module)
    add_library(${modNamespace}::${modName}_module ALIAS ${modName}_module)
endif ()

# ----- Tests --------------------------------------------------------------- #
if (BUILD_TESTING)
    # enable testing in this directory's scope: the umbrella calls
    # enable_testing() only after this subdirectory has been processed, so the
    # test would otherwise not be registered with CTest
    enable_testing()
    add_subdirectory(test)
endif ()

# ----- Install instructions ------------------------------------------------ #
# The following commands are used when installing the library
# and its CMake configuration files on the system.
# They are not required for local builds (see below).

include(GNUInstallDirs)

# Install the library
install(TARGETS ${modName}
        EXPORT ${modName}Targets
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} # .dll
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} # .so .dylib
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}) # .lib

# Install the module, whose interface is compiled again by each importer
if (SMSpp_BUILD_MODULE)
    install(TARGETS ${modName}_module
            EXPORT ${modName}Targets
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
            ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
            FILE_SET CXX_MODULES
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}/modules)
endif ()

# Install the headers
install(DIRECTORY include/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

# Install the auto-generated configuration header (see above).
install(FILES ${PROJECT_BINARY_DIR}/${modName}Config.h
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

# (Generate and) install the target import file, that allows other
# CMake projects to import the target.
install(EXPORT ${modName}Targets
        NAMESPACE ${modNamespace}::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Generate the package version file, that allows other
# CMake projects to know the version.
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY AnyNewerVersion)

# Generate the package configuration file, that allows other
# CMake projects to find the library with find_package().
configure_package_config_file(
        ${CMAKE_CURRENT_LIST_DIR}/cmake/${modName}Config.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the package version and configuration files.
install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the README and LICENSE files.
install(FILES
        ${CMAKE_CURRENT_LIST_DIR}/README.md
        ${CMAKE_CURRENT_LIST_DIR}/LICENSE
        DESTINATION ${CMAKE_INSTALL_DATADIR}/${modName})

# ----- Add the build tree to RPATH------------------------------------------ #
# Add the binary directory to RPATH, so executables that use
# dynamic loading will look into it.
if (hasParent)
    set(SMSPP_BUILD_RPATH
            "${SMSPP_BUILD_RPATH};${CMAKE_CURRENT_BINARY_DIR}"
            PARENT_SCOPE)
endif ()

# ----- Packaging support --------------------------------------------------- #
# The following commands allow one to build a proper package using CPack.
# See: https://cmake.org/cmake/help/latest/manual/cpack.1.html

# Using this with the umbrella project is too messy.
if (NOT hasParent)
    set(CPACK_PACKAGE_VENDOR "SMS++ Team")
    set(CPACK_PACKAGE_CONTACT "Donato Meoli")
    set(CPACK_PACKAGE_DESCRIPTION_SUMMARY ${PROJECT_DESCRIPTION})
    set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_LIST_DIR}/LICENSE")
    set(CPACK_RESOURCE_FILE_README "${CMAKE_CURRENT_LIST_DIR}/README.md")
    set(CPACK_SOURCE_IGNORE_FILES
            \\\\.git/
            \\\\.gitignore$
            \\\\.gitattributes$)
    include(CPack)
endif ()

# --------------------------------------------------------------------------- #
# Remove from the search paths the cmake directory we added at the beginning.
list(REMOVE_AT CMAKE_MODULE_PATH -1)

# --------------------------------------------------------------------------- #
