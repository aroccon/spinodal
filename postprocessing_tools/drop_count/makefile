#F90	= $(FC)

FC	= mpifort
LD	= $(FC)
SWP	=
RM	= /bin/rm -f
MP	=
OLEVEL	= -O3
FOPTS	= -mcmodel=medium -fconvert=big-endian  -ffixed-line-length-140 -fno-align-commons -fbounds-check -Wall -cpp  #-std=f2008ts -g
#FOPTS	= -align none -mcmodel medium -warn all
FFLAGS	= $(FOPTS) $(OLEVEL)
LIBS    =  -lm

LDFLAGS	= $(FOPTS) $(OLEVEL)
PROF	=

FLWOBJS = \
./module.f90 \
./read_input.f90 \
./read_fields.f90 \
./get_interface.f90 \
./flood_fill.f90 \
./main.f90

MOD	=
OBJS	= $(FLWOBJS)
EXEC    =  ./drop_count

$(EXEC):	$(OBJS)
	$(LD) $(FFLAGS) $(OBJS) $(LIBS) -o $@

clean:
	$(RM) $(EXEC) *.mod

.SUFFIXES: .o

.f90.o:
	$(FC)  -c $(FFLAGS) $<
