# This is a template of makefile for a single Fortran program. For a
# Fortran program made up of two sources files, with suffix ".f",
# without included file (no need for automatic creation of
# dependencies).

BINDIR	:= COMPILE

.SUFFIXES:
.SUFFIXES: .F90 .o .mod

############################################################
#
############################################################
IDIR=.
# Intel VERSION
#PNETINC=/home/etudiant/softs/intel/include
#LIBS=/home/etudiant/softs/intel/lib/libpnetcdf.a
# Gfortran VERSION
#PNETINC=/home/etudiant/softs/gnu/include
#LIBS=/home/etudiant/softs/gnu/lib64/libpnetcdf.a
PNETINC=/home/etudiant/M1-SOAC/softs/include/
#PNETINC=../include
LIBS=/home/etudiant/M1-SOAC/softs/lib/libpnetcdf.a
# This is a makefile for GNU make.


############################################################
# 1. Executable files and objects
############################################################

# Name of the source file containing the main program unit:
execut = numlab.exe

# Name of the source files, with suffix replaced by .o. 
# Are listed here the object files (*.o) that have to be 
# contructed by compiling the corresponding source file (*.F90):
object = $(BINDIR)/numlab_module_variables.o  $(BINDIR)/numlab_module_MPI.o $(BINDIR)/numlab_module_netcdf.o $(BINDIR)/numlab.o $(BINDIR)/numlab_fadv.o $(BINDIR)/numlab_fdiff.o $(BINDIR)/numlab_cyclic.o $(BINDIR)/numlab_output_ascii.o $(BINDIR)/numlab_OBC.o

############################################################
# 2. Compiler-dependent part
############################################################

# Name of the MPI command to be used to compile and link
# Fortran source files:
FC = mpif90

# Options of compilation to be used:
# Example of options with pre-processing conditionnal 
# directives:

FFLAGS = -g  -I${IDIR} -I${PNETINC}
#FFLAGS = -DNUMLAB_MPI -DNUMLAB_NETCDF -g -fbounds-check -I${IDIR} -I${PNETINC}

# External library to be used (dynamical links):
LDLIBS = ${LIBS}

############################################################
# 3. Rules
#
# The "rules" to construct your object and then executable
# output files based on your Fortran source files must
# be written as:
#
# target: dependencies
#         commands
#
# An example is:
# 
# your_file.o : your_file.F90 all-files-needed-to-construct-your_file.F90
#               gfortran your_file.F90 -o your_file.o
#
############################################################


# Rule
all: ${execut} | $(BINDIR)

# Rule
$(BINDIR):
	mkdir -p $(BINDIR)
	
# Rule 
$(BINDIR)/%.o: %.F90 | $(BINDIR)
	$(FC) $(CPPKEYS) $(OPTF) -c -o $@ $< $(FFLAGS)
	cpp $< $(BINDIR)/$*.f90
	
# Rule 
.PHONY: all clean

# Rule
${execut}: ${object}
	$(FC) -o $@ $^ $(FFLAGS) $(LIBS)
	
# Rule 
clean:
	@rm -rf $(BINDIR) numlab.exe
