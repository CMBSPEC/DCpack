
CC      = g++
CFLAGS  = -std=c++11 -O3

LIBPATH = $(BOOSTPATH) $(CUBAPATH) $(INCLUDEPATH) $(TOOLSPATH)
BOOSTPATH = -I/usr/local/lib/boost_1_68_0/ -I/nvme/aravenni/lib/boost_1_68_0/ 
CUBAPATH = -I/usr/local/lib/Cuba-4.2/ -L/usr/local/lib/Cuba-4.2/ \
           -I/nvme/aravenni/lib/Cuba-4.2 -L/nvme/aravenni/lib/Cuba-4.2 \
           -I/nvme/scratch/aravenni/lib/Cuba-4.2 -L/nvme/scratch/aravenni/lib/Cuba-4.2 \
           -I/nvme1/scratch/aravenni/lib/Cuba-4.2 -L/nvme1/scratch/aravenni/lib/Cuba-4.2 -lcuba

INCLUDEPATH = -I ./Include/
TOOLSPATH = -I ./Tools/

OPENMP  = -fopenmp

TARGET  = DCcalc
OBJS    = Source/setupfunctions.cpp 		\
          Source/DCfunctions.cpp 			\
          Source/GenericFunctions.cpp 		\
          Source/runmodes.cpp 				\
          Source/InterpolateTables.cpp		\
          Tools/adaptivesampling.cpp 		\
          Tools/parser.cpp 					\
          Tools/TrilinearInterpolation.cpp	\
          Tools/Patterson.cpp

$(TARGET) : main.cpp $(OBJS)
	$(CC) -o $@ $< $(OBJS) $(CFLAGS) $(OPENMP) $(FFLAGS) $(LIBPATH)
	
clean:
	rm -f *.o *.mod *~
	rm -f DCcalc
