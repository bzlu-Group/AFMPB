#
# Makefile for program Adaptive Fast Multipole Poisson Boltzmann (AFMPB) solver
# To test this package; plealse to type `make 63` or `make 66` 
#  or `make singular` to modify the source file

# Relaxtion    GMRES: type `make 63` to modify source file;
# Norelaxtion  GMRES: type `make 66` to modify source file;
# Singular Integrate: type `make 00` to modify source file;


C = icc
FORT = ifort
CFLAG = -O3 -std=c99
FFLAG = -O3
LFLAG = -nofor_main -lcilkrts

SRC = ./src
OBJ = ./build

SRCC = $(wildcard $(SRC)/*.c)
SRCF = $(wildcard $(SRC)/*.f)

OBJC = $(patsubst $(SRC)/%.c, $(OBJ)/%.o, $(SRCC))
OBJF = $(patsubst $(SRC)/%.f, $(OBJ)/%.o, $(SRCF))

EXEC =afmpb


all: $(EXEC)

$(EXEC): $(OBJC) $(OBJF)
	$(FORT) $(LFLAG) -o $(EXEC) $(OBJC) $(OBJF)
	cp afmpb example/
	@sed -i '415c\              A[i][it] = 0.0;' src/afmpb-solve.c

$(OBJ)/%.o: $(SRC)/%.c Makefile ./include/afmpb.h ./include/adap_fmm.h ./include/afmpb-config.h
	$(C) $(CFLAG) -c -I./include -o $@ $<

$(OBJ)/%.o: $(SRC)/%.f Makefile
	$(FORT) $(FFLAG) -c -o $@ $<

63:
	@sed -i '178c\          ac[numiter+1]=3;' src/afmpb-solve.c
66:
	@sed -i '178c\          ac[numiter+1]=6;' src/afmpb-solve.c
00:
	@sed -i '415c\              A[i][it] = kap/16*arep[ell];' src/afmpb-solve.c
01:
	@sed -i '415c\              A[i][it] = 0.0;' src/afmpb-solve.c


clean:
	rm -rf $(OBJ)/*.o
	rm -rf $(EXEC)
	rm -rf $(SRC)/*~ ./include/*~
	rm -rf *~
	rm -rf surfp.dat output.txt
