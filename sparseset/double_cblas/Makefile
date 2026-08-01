#! /bin/bash
SRCS		:= $(wildcard *.c)
OBJS		:= $(SRCS:.c=.o)

CC			:= cc
CFLAGS		:= -O3 -funroll-loops
ARCH		:= ar
ARCHFLAGS	:= cr

RANLIB		:= ranlib

BLASLIB		:= libblasslu.a
LIBDIR		:= ../lib

.PHONY: list clearobj clearlib clear

blasslu: $(OBJS)
	$(ARCH) $(ARCHFLAGS) $(BLASLIB) $(OBJS)
	$(RANLIB) $(BLASLIB)
	mv $(BLASLIB) $(LIBDIR)/$(BLASLIB)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Lists all sorces and object files in this folder
list:
	@echo "Sources: $(SRCS)"
	@echo "Object files: $(OBJS)"

clearobj:
	rm -rf *.o

clearlib:
	rm -rf $(LIBDIR)/$(BLASLIB)

clear:
	make clearobj
	make clearlib

# To see what's inside libblasslu.a after creating it, use the command : ar t libblasslu.a
