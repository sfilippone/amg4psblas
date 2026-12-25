include Make.inc


all:  mods objs lib
	@echo "====================================="
	@echo "AMG4PSBLAS libraries Compilation Successful."

objs: libdir mods amgobjs cbnd 
mods: libdir
	cd amgprec && $(MAKE) mods
lib:  objs
	cd amgprec && $(MAKE) lib
	cd cbind && $(MAKE)  lib

libdir:
	(if test ! -d lib ; then mkdir lib; fi)
	(if test ! -d include ; then mkdir include; fi)
	(if test ! -d modules ; then mkdir modules; fi;)	
	($(INSTALL_DATA) Make.inc  include/Make.inc.amg4psblas)
        
amgobjs: mods
	cd amgprec && $(MAKE) objs

cbnd: amgobjs
	cd cbind && $(MAKE)  objs

install: all
	mkdir -p $(INSTALL_LIBDIR) &&\
	   $(INSTALL_DATA) lib/*.a  $(INSTALL_LIBDIR)
	mkdir -p  $(INSTALL_INCLUDEDIR) &&\
	   $(INSTALL_DATA) Make.inc  $(INSTALL_INCLUDEDIR)/Make.inc.amg4psblas
	mkdir -p $(INSTALL_INCLUDEDIR) && \
	   $(INSTALL_DATA) include/*.h $(INSTALL_INCLUDEDIR)
	mkdir -p $(INSTALL_MODULESDIR) && \
	   $(INSTALL_DATA) modules/*$(.mod) $(INSTALL_MODULESDIR)
	mkdir -p  $(INSTALL_DOCSDIR) && \
	   /bin/cp -fr docs/*pdf docs/html $(INSTALL_DOCSDIR)
	mkdir -p  $(INSTALL_DOCSDIR) && \
	   $(INSTALL_DATA) README.md LICENSE $(INSTALL_DOCSDIR)
	mkdir -p  $(INSTALL_SAMPLESDIR) && \
		 mkdir -p  $(INSTALL_SAMPLESDIR)/simple &&\
	 	 mkdir -p  $(INSTALL_SAMPLESDIR)/advanced && \
		(cd samples/simple; /bin/cp -fr pdegen fileread $(INSTALL_SAMPLESDIR)/simple ) && \
		(cd samples/advanced; /bin/cp -fr pdegen fileread krylov $(INSTALL_SAMPLESDIR)/advanced )
	mkdir -p $(INSTALL_SAMPLESDIR)/cbind/prec_extensions && \
	   $(INSTALL_DATA) cbind/test/prec_extensions/Makefile \
	   cbind/test/prec_extensions/prec_extensions.c $(INSTALL_SAMPLESDIR)/cbind/prec_extensions
cleanlib:
	(cd lib; /bin/rm -f *.a *$(.mod) *$(.fh))
	(cd include; /bin/rm -f *.a *$(.mod) *$(.fh))
	(cd modules; /bin/rm -f *.a *$(.mod) *$(.fh))

distclean: clean samplesclean
	/bin/rm -fr Make.inc amgprec/amg_config.h

samplesclean: clean
	(cd samples/simple/fileread && $(MAKE) clean)
	(cd samples/simple/pdegen && $(MAKE) clean)
	(cd samples/advanced/fileread && $(MAKE) clean)
	(cd samples/advanced/pdegen && $(MAKE) clean)
	(cd samples/advanced/krylov && $(MAKE) clean)

check: all
	make check -C samples/advanced/pdegen
	$(MAKE) check -C samples/advanced/krylov

clean:  cleanlib
	(cd amgprec && $(MAKE) veryclean)
	(cd cbind && $(MAKE) veryclean)
