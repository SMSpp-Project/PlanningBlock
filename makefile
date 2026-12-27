##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of PlanningBlock                                                #
#                                                                            #
#   Note that $(SMS++INC) is assumed to include any -I directive             #
#   corresponding to external libraries needed by SMS++, at least to the     #
#   extent in which they are needed by the parts of SMS++ used by            #
#   PlanningBlock.                                                           #
#                                                                            #
#   Input:  $(CC)        = compiler command                                  #
#           $(SW)        = compiler options                                  #
#           $(SMS++INC)  = the -I$( core SMS++ directory )                   #
#           $(SMS++OBJ)  = the libSMS++ library itself                       #
#           $(libPBeFSINC) = the -I$( include directory of PBeFS )           #
#           $(libADSINC) = the -I$( include directory of ADS )               #
#           $(PBkSDR)    = the directory where the source is                 #
#                                                                            #
#   Output: $(PBkOBJ)    = the final object(s) / library                     #
#           $(PBkH)      = the .h files to include                           #
#           $(PBkINC)    = the -I$( source directory )                       #
#           $(PBkBPLIB)  = Boost.Filesystem, for Boost.Process below 1.80    #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

PBkOBJ = $(PBkSDR)/obj/PlanningBlock.o \
	$(PBkSDR)/obj/PlanningLandmarks.o \
	$(PBkSDR)/obj/PlanningMutexes.o \
	$(PBkSDR)/obj/PlanningRelaxationSolver.o \
	$(PBkSDR)/obj/FastDownwardSolver.o \
	$(PBkSDR)/obj/PlanningSASTask.o \
	$(PBkSDR)/obj/PlanningSearchSolver.o

PBkINC = -I$(PBkSDR)/include

# compatibility shim for Boost.Process 1, which the sources include from
# boost/process/v1: a Boost older than 1.86 has it only at the top of
# boost/process, and for each header there one in $(PBkSHIM) includes it,
# as in the CMake build [see shim/boost_process_v1.hpp.in]; the headers of
# Boost are looked for in $(BOOST_ROOT), in the usual directories and in
# those that the compiler searches by itself, as on MSYS2 [see
# extlib/makefile-sysinc]
PBkBOOST = $(firstword $(foreach d, $(libBOOSTBSCDIR)/include /usr/include \
	/usr/local/include /opt/homebrew/include /opt/local/include \
	$(SMSppSYSDIRS), $(if $(wildcard $(d)/boost/process.hpp),$(d))))
PBkSHIM = $(PBkSDR)/obj/boost-shim
ifeq ($(wildcard $(PBkBOOST)/boost/process/v1/child.hpp),)
PBkBPH = $(filter-out %/v2.hpp,$(wildcard $(PBkBOOST)/boost/process/*.hpp))
PBkSHIMH = $(addprefix $(PBkSHIM)/boost/process/v1/,$(notdir $(PBkBPH)))
PBkINC += -I$(PBkSHIM)
endif

# Boost.Process takes its paths from the std::filesystem from Boost 1.80 on,
# where BOOST_PROCESS_USE_STD_FS selects it, and from the compiled
# Boost.Filesystem before, which $(PBkBPLIB) links from the lib directory
# beside the headers, as in the CMake build
PBkBOOSTV = $(shell sed -n 's/^.define BOOST_VERSION //p' \
	$(PBkBOOST)/boost/version.hpp)
ifeq ($(shell test 0$(PBkBOOSTV) -ge 108000 && echo y),y)
PBkBPDEF = -DBOOST_PROCESS_USE_STD_FS
PBkBPLIB =
else
PBkBPDEF =
PBkBPLIB = -L"$(dir $(PBkBOOST))lib" -lboost_filesystem
endif

PBkH   = $(PBkSDR)/include/PlanningBlock.h \
	$(PBkSDR)/include/PlanningLandmarks.h \
	$(PBkSDR)/include/PlanningMutexes.h \
	$(PBkSDR)/include/PlanningRelaxationSolver.h \
	$(PBkSDR)/include/FastDownwardSolver.h \
	$(PBkSDR)/include/PlanningSASTask.h \
	$(PBkSDR)/include/PlanningSearchSolver.h

# the C++20 module [see makefile-mod of SMS++] - - - - - - - - - - - - - - -
# the prefixes of the modules of the dependencies (e.g., UCBck) go in place
# of SMS++

$(eval $(call SMSppMODrule,PBk,$(PBkSDR),PlanningBlock,\
	smspp.planningblock,MCFBk))

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(PBkOBJ) $(PBkSDR)/*~
	rm -rf $(PBkSHIM)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

$(PBkSDR)/obj/PlanningBlock.o: $(PBkSDR)/src/PlanningBlock.cpp \
	$(PBkSDR)/include/PlanningBlock.h \
	$(PBkSDR)/include/PlanningLandmarks.h \
	$(PBkSDR)/include/PlanningMutexes.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningBlock.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

$(PBkSDR)/obj/PlanningLandmarks.o: $(PBkSDR)/src/PlanningLandmarks.cpp \
	$(PBkSDR)/include/PlanningLandmarks.h \
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningLandmarks.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

$(PBkSDR)/obj/PlanningMutexes.o: $(PBkSDR)/src/PlanningMutexes.cpp \
	$(PBkSDR)/include/PlanningMutexes.h \
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningMutexes.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

$(PBkSDR)/obj/PlanningRelaxationSolver.o: \
	$(PBkSDR)/src/PlanningRelaxationSolver.cpp \
	$(PBkSDR)/include/PlanningRelaxationSolver.h \
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningRelaxationSolver.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

$(PBkSDR)/obj/FastDownwardSolver.o: $(PBkSDR)/src/FastDownwardSolver.cpp \
	$(PBkSDR)/include/FastDownwardSolver.h \
	$(PBkSDR)/include/PlanningBlock.h $(PBkSHIMH) $(MCFBkH) $(SMS++H) \
	$(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/FastDownwardSolver.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(PBkBPDEF) $(SW)

$(PBkSDR)/obj/PlanningSASTask.o: $(PBkSDR)/src/PlanningSASTask.cpp \
	$(PBkSDR)/include/PlanningSASTask.h \
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningSASTask.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

$(PBkSDR)/obj/PlanningSearchSolver.o: \
	$(PBkSDR)/src/PlanningSearchSolver.cpp \
	$(PBkSDR)/include/PlanningSearchSolver.h \
	$(PBkSDR)/include/PlanningSASTask.h \
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/PlanningSearchSolver.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(libPBeFSINC) $(libADSINC) $(SW)

$(PBkSHIM)/boost/process/v1/%.hpp: $(PBkSDR)/shim/boost_process_v1.hpp.in
	mkdir -p $(@D)
	sed 's|@hdr@|$*.hpp|g' $< > $@

########################## End of makefile ###################################
