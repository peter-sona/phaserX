.SUFFIXS : .cc .o
GCC	= g++
CFLAGS	= -O2 -Wall -g

LIB	= -L../lib -lbiofiles -ltrace -pthread -L/usr/lib -L/usr/local/lib -lz
SRC 	= main.cc	hla_scan.cc	visual.cc	bamToFastq.cc	mapping.cc	determine_type.cc
OBJECT	= main.o 	hla_scan.o	visual.o	bamToFastq.o	mapping.o	determine_type.o
TARGET	= HAPLOscan

.cc.o :
	$(GCC) $(CFLAGS) -c $<

all : $(TARGET)

$(TARGET) : $(OBJECT)
	$(GCC) -o ../bin/$@ $(OBJECT) $(CFLAGS) $(LIB)

clean :
	rm -f *.o ../bin/$(TARGET)

	
