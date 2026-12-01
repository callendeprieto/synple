#
#	makefile for synspec
#

F90 = gfortran 
OPT = -Ofast -fno-automatic #-ftree-vectorize

SOURCE = synspec2.01.f 

SOURCE_MODULES = syn_modules.f syn_alloc.f

MODS = accura.mod  heprf.mod   modelp.mod  optabl.mod  synthp.mod \
       allarn.mod  hydprf.mod  molist.mod  params.mod  topdat.mod \
       eospar.mod  lindat.mod  opadat.mod  photcs.mod  wincom.mod \
       diffus.mod  hydxen.mod

OBJS = $(SOURCE_MODULES:.f=.o) 

all: compile install

compile: synspec2.01 rotin list2bin

install: ../bin synspec2.01 rotin list2bin
	mv synspec2.01 ../bin/
	mv rotin ../bin/
	mv list2bin ../bin/

../bin:
	mkdir ../bin

synspec2.01:  ${OBJS} ${SOURCE}
	${F90}  -o synspec2.01 ${OPT}  ${SOURCE}

rotin: rotin.f
	${F90}  ${OPT} rotin.f -o rotin

list2bin: list2bin.f
	${F90} ${OPT} list2bin.f -o list2bin

%.o : %.f 
	${F90} -c ${OPT} ${SOURCE_MODULES}

clean: 
	rm -f synspec2.01 rotin list2bin ../bin/synspec2.01 ../bin/rotin ../bin/list2bin ${MODS} ${OBJS}


