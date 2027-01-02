#
# make file for HAMISH
#
# RSC 01-JAN-2008
#
#

# Fortran compiler
# modified for ARCHER
# modified for F90
#FC = ftn
#FC = mpif77
FC = mpifort

# Compiler options
#
# Non-optimized compilation with bounds checking
#FFLAGS = -g -fimplicit-none -fbounds-check -Wall
# With traps and PIC
#FFLAGS = -g -fimplicit-none -fcheck=all -ffpe-trap=invalid,zero,overflow,denormal -fPIC -Wall
#FFLAGS = -g -fimplicit-none -fcheck=all -ffpe-trap=invalid,zero,overflow,denormal -frecursive -Wall
#FFLAGS = -g -fimplicit-none -fcheck=all -ffpe-trap=invalid,zero,overflow,denormal -fmax-stack-var-size=50000000 -Wall
#FFLAGS = -g -fimplicit-none -fcheck=all -ffpe-trap=invalid,zero,overflow,denormal -fstack-arrays -Wall
# With profiling
#FFLAGS = -pg -fimplicit-none -Wall
# With optimisation
#FFLAGS = -O3 -fimplicit-none -Wall
# modified for ARCHER2
#FFLAGS = -O3 -fimplicit-none -fPIC -Wall -mcmodel=medium -fallow-argument-mismatch
# With optimisation and PIC
#FFLAGS = -O3 -fimplicit-none -fPIC -Wall
#FFLAGS = -O3 -fimplicit-none -fPIC -fmax-stack-var-size=50000000 -Wall
#FFLAGS = -O3 -fimplicit-none -fPIC -frecursive -Wall
FFLAGS = -O3 -fimplicit-none -frecursive -Wall

# OpenMP: runs on OMP_NUM_THREADS cores for each process, or one if not set
# Leave empty to build without OpenMP
# The solver itself does not use a GPU yet
OMPFLAG = -fopenmp -foffload=disable

# Trial on an NVIDIA GPU, for "make gputrial" only
# Needs GCC 12 or later and the package gcc-offload-nvptx
GPUFLAG = -fopenmp -foffload=nvptx-none -foffload-options=-lm

# Source files
SRC =   data_types.F90 case_sizes.F90 com_hamish.F90 cell_work.F90 \
	hamish.F90 steppr.F90 rhscel.F90 \
	csterm.F90 uhrate.F90 ehrate.F90 chrate.F90 chothr.F90 \
        temper.F90 temprm.F90 tempin.F90 tempth.F90 temprs.F90 \
	enthpy.F90 cpmval.F90 cpaval.F90 cpdval.F90 cvdval.F90 \
	tranco.F90 trancd.F90 \
	rieman.F90 \
	crepol.F90 crepor.F90 creref.F90 crelib.F90 crestr.F90 \
	creres.F90 crestn.F90 \
	crspol.F90 crelim.F90 cresum.F90 cresad.F90 cresin.F90 crestt.F90 \
	crcond.F90 crcocf.F90 cresto.F90 crescf.F90 \
	cevlgp.F90 cevall.F90 cevalr.F90 \
       	cdvalx.F90 cdvaly.F90 cdvalz.F90 \
        cdvalc.F90 cdprim.F90 cdprmc.F90 c2valc.F90 c2prmc.F90 \
	cfstor.F90 cfluxf.F90 cfsumm.F90 cflbcf.F90 cfhtab.F90 \
	bcinit.F90 bcsync.F90 bcstep.F90 bcssym.F90 \
	bcdens.F90 bctemp.F90 bcvelc.F90 bcmasf.F90 bcpres.F90 \
        turbin.F90 partrb.F90 diftrb.F90 difcel.F90 difcbc.F90 \
        flamin.F90 flamod.F90 erfunc.F90 erfinv.F90 \
	starth.F90 finish.F90 \
	output.F90 tempop.F90 reso1d.F90 \
	indata.F90 contin.F90 chemin.F90 conrep.F90 chmrep.F90 celrep.F90 \
	diffin.F90 difrep.F90 radcal.F90 radnin.F90 radrep.F90 \
	adaptm.F90 admchk.F90 dfinit.F90 refdat.F90 refcel.F90 resvar.F90 \
	refder.F90 derefn.F90 drefin.F90 drfact.F90 drfgrc.F90 \
	refine.F90 refact.F90 refgrc.F90 refval.F90 \
	trebal.F90 retree.F90 releaf.F90 lhtree.F90 \
	adptin.F90 refdin.F90 \
	stncon.F90 stnlay.F90 stnarc.F90 stnlhr.F90 stnexh.F90 \
	stnnhc.F90 stncst.F90 stnfnh.F90 stncom.F90 stnsar.F90 \
	stncat.F90 stnhal.F90 stnocf.F90 stinit.F90 stnlin.F90 \
	stnsec.F90 stnsan.F90 stnsmi.F90 stnhcn.F90 \
	stnrep.F90 stnrcf.F90 stnout.F90 stname.F90 stnnoc.F90 stnncf.F90 \
	adaptt.F90 dtinit.F90 rkstep.F90 rklast.F90 \
	sortem.F90 sortmc.F90 sortin.F90 sorti3.F90 sortri.F90 \
	remdup.F90 remdmc.F90 remdin.F90 remdi2.F90 remcen.F90 remdmi.F90 \
	svdcmp.F90 \
	dbufup.F90 dunbuf.F90 dshift.F90 \
	pardom.F90 glodom.F90 contab.F90 domrep.F90 \
	parfer.F90 parbin.F90 parbal.F90 ptable.F90 partre.F90 \
	parlay.F90 parcel.F90 \
	dmstat.F90 dminit.F90 dmrefn.F90 dmsten.F90 dmstep.F90 dmnoct.F90 \
	stnsst.F90 stndmi.F90 stndms.F90 stndmm.F90 stndmh.F90 stndmo.F90 \
	erinit.F90 erhand.F90

# Include files
#INC = com_hamish.h

# Libraries: need separate compilation in their own subdirectories
# FFTs; random number generators
# MPI libraries
LIBS = octlib/octlib.a mcmlib/mcmlib.a rndlib/rndlib.a parlib/parlib.a -lm

# Object files are the same as the source files but with .o rather than .f
# Object files are the same as the source files but with .o rather than .F90
OBJS=$(SRC:.F90=.o)

# Default compilation of .F90 files to .o
.F90.o: $(FC) $(INC) -c $<

%.o: %.F90
	$(FC) $(FFLAGS) $(OMPFLAG) -O3 -c $<

# Full make of hamish
all: hamish

hamish: $(OBJS)
	$(FC) $(OMPFLAG) $(OBJS) -o hamish $(LIBS)

# Shared modules: a change to one of these recompiles everything that uses it
case_sizes.o: data_types.o
com_hamish.o: case_sizes.o
cell_work.o: com_hamish.o
$(filter-out data_types.o case_sizes.o com_hamish.o cell_work.o,$(OBJS)): cell_work.o

# Trial of reaction rates and molecular transport on a GPU
# These files are compiled again for the GPU; the rest is the same as hamish
GPUSRC = com_hamish chrate chothr tranco gpusnd gpurat gputrn gputrial
GPUOBJS = $(GPUSRC:=.gpu.o)

%.gpu.o: %.F90
	$(FC) $(FFLAGS) $(GPUFLAG) -O3 -c $< -o $@

$(GPUOBJS): cell_work.o

gputrial: $(GPUOBJS) $(filter-out hamish.o $(GPUSRC:=.o),$(OBJS))
	$(FC) $(GPUFLAG) $^ -o gputrial $(LIBS)

# Add -pg for profiling
#hamish: $(OBJS)
#	$(FC) $(OBJS) -o hamish $(LIBS)
#	$(FC) $(OBJS) -pg -o hamish $(LIBS)

# Command to clean up after
clean:
	$(RM) *.o hamish gputrial core
