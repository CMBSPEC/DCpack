
CC      = g++
CFLAGS  = -std=c++11 -O3

LIBPATH = $(BOOSTPATH) $(CUBAPATH) $(THISPATH)
BOOSTPATH = -I/usr/local/lib/boost_1_68_0/ -I/nvme/aravenni/lib/boost_1_68_0/ 
CUBAPATH = -I/usr/local/lib/Cuba-4.2/ -L/usr/local/lib/Cuba-4.2/ \
           -I/nvme/aravenni/lib/Cuba-4.2 -L/nvme/aravenni/lib/Cuba-4.2 \
           -I/nvme/scratch/aravenni/lib/Cuba-4.2 -L/nvme/scratch/aravenni/lib/Cuba-4.2 \
           -I/nvme1/scratch/aravenni/lib/Cuba-4.2 -L/nvme1/scratch/aravenni/lib/Cuba-4.2 -lcuba
THISPATH = -I ./

OPENMP  = -fopenmp

TARGET  = DCcalc
OBJS    = setupfunctions.cpp DCfunctions.cpp adaptivesampling.cpp Patterson.cpp \
          GenericFunctions.cpp runmodes.cpp parser.cpp InterpolateTables.cpp   \
          Tools/TrilinearInterpolation.cpp

$(TARGET) : main.cpp $(OBJS)
	$(CC) -o $@ $< $(OBJS) $(CFLAGS) $(OPENMP) $(FFLAGS) $(LIBPATH)
	
clean:
	rm -f *.o *.mod *~
	rm -f DCcalc

tidy: clean
	rm -f compute_profile_ks
	rm -f x500_pgas_tsz.txt
	rm -f xvir_pgas_tsz.txt
