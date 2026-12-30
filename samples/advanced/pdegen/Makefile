AMGDIR=../../..
AMGINCDIR=$(AMGDIR)/include
include $(AMGINCDIR)/Make.inc.amg4psblas
AMGMODDIR=$(AMGDIR)/modules
AMGLIBDIR=$(AMGDIR)/lib
AMG_LIBS=-L$(AMGLIBDIR) -lpsb_linsolve -lamg_prec -lpsb_prec 
FINCLUDES=$(FMFLAG). $(FMFLAG)$(AMGMODDIR) $(FMFLAG)$(AMGINCDIR) $(PSBLAS_INCLUDES) $(FIFLAG).
# This code will include the appropriate defines and libraries
# if you have compiled the main PSBLAS library with CUDA support
include $(PSBLASDIR)/include/Make.inc.psblas
PSBLIBDIR=$(PSBLASDIR)/lib/
FINCLUDES=$(FMFLAG). $(FMFLAG)$(AMGMODDIR) $(FMFLAG)$(AMGINCDIR) $(PSBLAS_INCLUDES) $(FIFLAG). 
AMG_LIB=-L$(AMGLIBDIR) -lamg_prec 
PSBLAS_LIB= -L$(LIBDIR) -L$(PSBLIBDIR) $(LPSB_CUDA) -lpsb_util -lpsb_linsolve -lpsb_prec -lpsb_base -lpsb_ext -lpsb_util -lpsb_base
LDLIBS=$(PSBLDLIBS) $(PSBGPULDLIBS)
FDEFINES=$(AMGFDEFINES) $(FCUDEFINES)

LINKOPT=-lstdc++
EXEDIR=./runs
DGEN2D=amg_d_pde2d_poisson_mod.o amg_d_pde2d_exp_mod.o \
  amg_d_pde2d_gauss_mod.o amg_d_pde2d_box_mod.o
DGEN3D=amg_d_pde3d_poisson_mod.o amg_d_pde3d_exp_mod.o \
  amg_d_pde3d_gauss_mod.o amg_d_pde3d_box_mod.o 	
SGEN2D=amg_s_pde2d_poisson_mod.o amg_s_pde2d_exp_mod.o \
  amg_s_pde2d_gauss_mod.o amg_s_pde2d_box_mod.o
SGEN3D=amg_s_pde3d_poisson_mod.o amg_s_pde3d_exp_mod.o \
  amg_s_pde3d_gauss_mod.o amg_s_pde3d_box_mod.o 	

all: amg_s_pde3d amg_d_pde3d amg_s_pde3d_block amg_d_pde3d_block amg_d_pde3d_sstepbatch amg_s_pde2d amg_d_pde2d

amg_d_pde3d: amg_d_pde3d.o amg_d_genpde_mod.o $(DGEN3D) data_input.o
	$(FLINK) $(LINKOPT) amg_d_pde3d.o  amg_d_genpde_mod.o $(DGEN3D) data_input.o \
         -o amg_d_pde3d $(AMG_LIBS) $(PSBLAS_LIBS) $(AMG_LDLIBS) $(LDLIBS)
	/bin/mv amg_d_pde3d $(EXEDIR)

amg_d_pde3d_block: amg_d_pde3d_block.o amg_d_genpde_mod.o $(DGEN3D) data_input.o
	$(FLINK) $(LINKOPT) amg_d_pde3d_block.o  amg_d_genpde_mod.o $(DGEN3D) data_input.o \
         -o amg_d_pde3d_block $(AMG_LIBS) $(PSBLAS_LIBS) $(AMG_LDLIBS) $(LDLIBS)
	/bin/mv amg_d_pde3d_block $(EXEDIR)

amg_d_pde3d_sstepbatch: amg_d_pde3d_sstepbatch.o amg_d_genpde_mod.o $(DGEN3D) data_input.o
	$(FLINK) $(LINKOPT) amg_d_pde3d_sstepbatch.o amg_d_genpde_mod.o $(DGEN3D) data_input.o \
         -o amg_d_pde3d_sstepbatch $(AMG_LIBS) $(PSBLAS_LIBS) $(AMG_LDLIBS) $(LDLIBS)
	/bin/mv amg_d_pde3d_sstepbatch $(EXEDIR)

amg_s_pde3d: amg_s_pde3d.o amg_s_genpde_mod.o $(SGEN3D) data_input.o
	$(FLINK) $(LINKOPT) amg_s_pde3d.o  amg_s_genpde_mod.o  $(SGEN3D) data_input.o \
         -o amg_s_pde3d $(AMG_LIBS) $(PSBLAS_LIBS) $(LDLIBS)
	/bin/mv amg_s_pde3d $(EXEDIR)

amg_s_pde3d_block: amg_s_pde3d_block.o amg_s_genpde_mod.o $(SGEN3D) data_input.o
	$(FLINK) $(LINKOPT) amg_s_pde3d_block.o  amg_s_genpde_mod.o  $(SGEN3D) data_input.o \
         -o amg_s_pde3d_block $(AMG_LIBS) $(PSBLAS_LIBS) $(LDLIBS)
	/bin/mv amg_s_pde3d_block $(EXEDIR)

amg_d_pde2d: amg_d_pde2d.o amg_d_genpde_mod.o  $(DGEN2D) data_input.o
	$(FLINK) $(LINKOPT) amg_d_pde2d.o amg_d_genpde_mod.o $(DGEN2D) data_input.o \
         -o amg_d_pde2d $(AMG_LIBS) $(PSBLAS_LIBS) $(LDLIBS)
	/bin/mv amg_d_pde2d $(EXEDIR)

amg_s_pde2d: amg_s_pde2d.o amg_s_genpde_mod.o $(SGEN2D) data_input.o
	$(FLINK) $(LINKOPT) amg_s_pde2d.o amg_s_genpde_mod.o $(SGEN2D) data_input.o \
          -o amg_s_pde2d $(AMG_LIBS) $(PSBLAS_LIBS) $(LDLIBS)
	/bin/mv amg_s_pde2d $(EXEDIR)

amg_d_pde3d.o amg_d_pde3d_sstepbatch.o amg_s_pde3d.o amg_d_pde2d.o amg_s_pde2d.o: data_input.o

amg_d_pde3d_block.o: amg_d_genpde_mod.o $(DGEN3D) data_input.o
amg_d_pde3d.o: amg_d_genpde_mod.o $(DGEN3D)
amg_d_pde3d_sstepbatch.o: amg_d_genpde_mod.o $(DGEN3D)
amg_s_pde3d_block.o: amg_s_genpde_mod.o $(SGEN3D) data_input.o
amg_s_pde3d.o: amg_s_genpde_mod.o $(SGEN3D) 
amg_d_pde2d.o: amg_d_genpde_mod.o $(DGEN2D)
amg_s_pde2d.o: amg_s_genpde_mod.o $(SGEN2D)

amg_d_genpde_mod.o: $(DGEN3D)
amg_s_genpde_mod.o: $(SGEN3D)
amg_d_genpde_mod.o: $(DGEN2D)
amg_s_genpde_mod.o: $(SGEN2D)

check: all
	cd runs && ./amg_d_pde2d <amg_pde2d.inp && ./amg_s_pde2d<amg_pde2d.inp

clean:
	/bin/rm -f data_input.o *.o *$(.mod)\
        $(EXEDIR)/amg_d_pde3d_block $(EXEDIR)/amg_s_pde3d_block \
        $(EXEDIR)/amg_d_pde3d  $(EXEDIR)/amg_s_pde3d $(EXEDIR)/amg_d_pde2d  $(EXEDIR)/amg_s_pde2d

verycleanlib:
	(cd ../..; make veryclean)

lib:
	(cd ../../; make library)
