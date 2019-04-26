
CC      = g++
CFLAGS  = -std=c++11 -O3

OPENMP  = -fopenmp

TARGET  = DCcalc
OBJS    = setupfunctions.cpp DCfunctions.cpp adaptivesampling.cpp Patterson.cpp GenericFunctions.cpp libcuba.a

$(TARGET) : main.cpp $(OBJS)
	$(CC) -o $@ $< $(OBJS) $(CFLAGS) $(OPENMP) $(FFLAGS)
	
clean:
	rm -f *.o *.mod *~
	rm -f DCcalc

tidy: clean
	rm -f compute_profile_ks
	rm -f x500_pgas_tsz.txt
	rm -f xvir_pgas_tsz.txt
