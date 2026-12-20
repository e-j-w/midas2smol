G2S_OBJECTS = unpackers/config.o unpackers/griffin2smol.o unpackers/midas-format.o unpackers/grif-format.o unpackers/reorder.o unpackers/default_sort.o
Y2S_OBJECTS = unpackers/yield2smol.o unpackers/yield-midas-format.o
INC = -I./common -I./unpackers -I./sortcode

CFLAGS  = -g -O2
CC = gcc

all: griffin2smol yield2smol EGamma_noAB_mca_SMOL EGamma_YieldStationCoinc_mca_SMOL

griffin2smol: $(G2S_OBJECTS)
	$(CC) $(CFLAGS) $(INC) -o $@ $(G2S_OBJECTS) -rdynamic -lz -ldl -lm -lpthread

yield2smol: $(Y2S_OBJECTS)
	$(CC) $(CFLAGS) $(INC) -o $@ $(Y2S_OBJECTS) -rdynamic -lz -ldl -lm

EGamma_noAB_mca_SMOL: sortcode/EGamma_noAB_mca_SMOL.c sortcode/EGamma_noAB_mca_SMOL.h common/smol-format.h common/sort_common.o
	$(CC) $(CFLAGS) $(INC) sortcode/EGamma_noAB_mca_SMOL.c -o EGamma_noAB_mca_SMOL

EGamma_YieldStationCoinc_mca_SMOL: sortcode/EGamma_YieldStationCoinc_mca_SMOL.c sortcode/EGamma_YieldStationCoinc_mca_SMOL.h common/smol-format.h common/sort_common.o
	$(CC) $(CFLAGS) $(INC) sortcode/EGamma_YieldStationCoinc_mca_SMOL.c -o EGamma_YieldStationCoinc_mca_SMOL

.c.o:
	$(CC) $(INC) -c $(CFLAGS) $< -o $@

unpackers/config.o:       unpackers/config.c unpackers/config.h unpackers/griffin2smol.h
unpackers/grif-format.o:  unpackers/grif-format.c unpackers/griffin2smol.h unpackers/grif-format.h unpackers/midas-format.h
unpackers/midas-format.o: unpackers/midas-format.c unpackers/griffin2smol.h unpackers/midas-format.h
unpackers/default_sort.o: unpackers/default_sort.c unpackers/config.h common/smol-format.h unpackers/grif-format.h
unpackers/griffin2smol.o: unpackers/griffin2smol.c unpackers/config.h common/smol-format.h unpackers/grif-format.h unpackers/midas-format.h
unpackers/reorder.o:      unpackers/reorder.c unpackers/griffin2smol.h unpackers/midas-format.h
unpackers/yield-midas-format.o:   unpackers/yield-midas-format.c unpackers/yield-midas-format.h
unpackers/yield2smol.o:   unpackers/yield2smol.c common/smol-format.h unpackers/yield-midas-format.h
common/sort_common.o:     common/sort_common.c common/sort_common.h common/smol-format.h

#SOURCES = config.c griffin2smol.c midas-format.c grif-format.c \
            reorder.c default_sort.c

clean:
	rm -f */*.o griffin2smol yield2smol EGamma_noAB_mca_SMOL EGamma_YieldStationCoinc_mca_SMOL

# if there is a file called "clean", above will fail without this ...
.PHONY: clean
