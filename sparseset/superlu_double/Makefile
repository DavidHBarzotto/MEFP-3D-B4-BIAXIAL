# /bin/bash

DBLDIR		:= double
AUXDIR		:= auxiliars
INCDIR		:= includes
DBLSRC		:= $(wildcard $(DBLDIR)/*.c)
AUXSRC		:= $(wildcard $(AUXDIR)/*.c)
INTSRC		:= fortran_interface.c 
DBLOBJ		:= $(DBLSRC:.c=.o)
AUXOBJ		:= $(AUXSRC:.c=.o)
INTOBJ		:= fortran_interface.o
LIBDIR		:= ../lib


CC			:= cc
CFLAGS		:= -O3 -funroll-loops
CFLAGS		+= -Wno-unused-result -Wno-implicit-function-declaration
ARCH		:= ar
ARCHFLAGS	:= cr

RANLIB		:= ranlib

SLULIB		:= libsuperlu.a

.PHONY: list clearobj clearlib clear

slulib: $(AUXOBJ) $(DBLOBJ) $(INTOBJ)
	$(ARCH) $(ARCHFLAGS) $(SLULIB) $(AUXOBJ) $(DBLOBJ) $(INTOBJ)
	$(RANLIB) $(SLULIB)
	mv $(SLULIB) $(LIBDIR)/$(SLULIB) 

%.o: %.c
	$(CC) -I$(INCDIR) $(CFLAGS) -c $< -o $@ -lm

list:
	@echo "Auxiliar files directory: $(AUXDIR)"
	@echo "Header files directory: $(INCDIR)"
	@echo "Double files directory: $(DBLDIR)"
	@echo "Double source files: $(DBLSRC)"
	@echo "Auxiliar source files: $(AUXSRC)"
	@echo "Double object files: $(DBLOBJ)"
	@echo "Auxiliar object files: $(AUXOBJ)"

clearobj:
	rm -rf $(AUXDIR)/*.o
	rm -rf $(DBLDIR)/*.o
	rm -rf $(INTOBJ)
	
clearlib:
	rm -rf $(LIBDIR)/$(SLULIB)

clear:
	make clearobj
	make clearlib

