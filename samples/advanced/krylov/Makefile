AMGDIR=../../..
AMGINCDIR=$(AMGDIR)/include
include $(AMGINCDIR)/Make.inc.amg4psblas
AMGMODDIR=$(AMGDIR)/modules
AMGLIBDIR=$(AMGDIR)/lib
AMG_LIBS=-L$(AMGLIBDIR) -lamg_prec -lpsb_krylov
FINCLUDES=$(FMFLAG). $(FMFLAG)$(AMGMODDIR) $(FMFLAG)$(AMGINCDIR) $(PSBLAS_INCLUDES) $(FIFLAG).
FDEFINES=$(AMGFDEFINES) $(FCUDEFINES)
LDLIBS=$(AMGLDLIBS) $(PSBGPULDLIBS)

EXEDIR=./runs
SAMPLE_KINDS=lyapunov lyapunov_block
ARITHMETICS=s d c z
SAMPLES=$(foreach kind,$(SAMPLE_KINDS),$(foreach arith,$(ARITHMETICS),amg_$(arith)$(kind)_sample))
EXES=$(addprefix $(EXEDIR)/,$(SAMPLES))
MPIRUN?=mpirun
MPI_NP?=2

.PHONY: all $(SAMPLES) check clean
all: $(SAMPLES)

$(EXEDIR):
	mkdir -p $@

$(SAMPLES): %: $(EXEDIR)/%

data_input.o: ../pdegen/data_input.f90
	$(FC) $(FCFLAGS) $(FINCLUDES) -c $< -o $@

$(SAMPLES:=.o): data_input.o

$(EXES): $(EXEDIR)/%: %.o data_input.o $(AMGLIBDIR)/libamg_prec.a $(PSBLAS_LIBDIR)/libpsb_krylov.a | $(EXEDIR)
	$(FLINK) $(LOPT) $< data_input.o -o $(@F) $(AMG_LIBS) $(PSBLAS_LIBS) $(LDLIBS)
	/bin/mv $(@F) $(EXEDIR)

check: all
	@set -e; cd $(EXEDIR); for kind in $(SAMPLE_KINDS); do \
	  for arith in $(ARITHMETICS); do \
	    $(MPIRUN) -n $(MPI_NP) ./amg_$${arith}$${kind}_sample amg_$${kind}2d.inp; \
	    $(MPIRUN) -n $(MPI_NP) ./amg_$${arith}$${kind}_sample amg_$${kind}3d.inp; \
	  done; \
	done

clean:
	$(RM) $(SAMPLES:=.o) data_input.o data_input$(.mod) data_input.smod $(EXES)
