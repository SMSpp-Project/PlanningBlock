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
#               $(PBkSDR)  = the directory where the source is               #
#                                                                            #
#   Output: $(PBkOBJ)  = the final object(s) / library                       #
#                    $(PBkH)    = the .h files to include                    #
#                  $(PBkINC)  = the -I$( source directory )                  #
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
	$(PBkSDR)/include/PlanningBlock.h $(MCFBkH) $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(PBkSDR)/src/FastDownwardSolver.cpp -o $@ \
	$(PBkINC) $(MCFBkINC) $(SMS++INC) $(SW)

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

########################## End of makefile ###################################
