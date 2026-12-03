# Makefile for WAVE0, WAVE1, WAVE0F-2DEP, WAVE1F
#
#FC=ifort
#FFLAGS=-O2 -ftz -ip -ipo -axP -align all -extend_source
FC=gfortran
FFLAGS=-O2 -ffixed-form -ffixed-line-length-132 

all : wave0 wave1 wave0f-2dep wave1f

wave0  : wave0.f msubs.f bsstep.f rzextr.f mmid.f interp.f
	${FC} -o $@ ${FFLAGS} wave0.f msubs.f bsstep.f rzextr.f mmid.f interp.f 

wave1  : wave1.f lgndrl.f invft.f 
	${FC} -o $@ ${FFLAGS} wave1.f lgndrl.f invft.f 

wave0f-2dep  : wave0f-2dep.f msubs.f bsstep.f rzextr.f mmid.f interp.f
	${FC} -o $@ ${FFLAGS} wave0f-2dep.f msubs.f bsstep.f rzextr.f mmid.f interp.f 

wave1f  : wave1f.f lgndrl.f invft.f 
	${FC} -o $@ ${FFLAGS} wave1f.f lgndrl.f invft.f 

