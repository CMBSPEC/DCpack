
CC      = g++
CFLAGS  = -std=c++11 -O3

LIBPATH = $(BOOSTPATH) $(CUBAPATH)
BOOSTPATH = -I/usr/local/lib/boost_1_68_0/
CUBAPATH = -I/usr/local/lib/Cuba-4.2/ -L/usr/local/lib/Cuba-4.2/ -lcuba

OPENMP  = -fopenmp

TARGET  = DCcalc
OBJS    = setupfunctions.cpp DCfunctions.cpp adaptivesampling.cpp Patterson.cpp GenericFunctions.cpp

$(TARGET) : main.cpp $(OBJS)
	$(CC) -o $@ $< $(OBJS) $(CFLAGS) $(OPENMP) $(FFLAGS) $(LIBPATH)
	
clean:
	rm -f *.o *.mod *~
	rm -f DCcalc

tidy: clean
	rm -f compute_profile_ks
	rm -f x500_pgas_tsz.txt
	rm -f xvir_pgas_tsz.txt
