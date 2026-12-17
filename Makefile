M2S_OBJECTS = config.o midas2smol.o midas-format.o grif-format.o \
          reorder.o default_sort.o
Y2S_OBJECTS = yield2smol.o yield-midas-format.o

CFLAGS  = -g -O2

all: midas2smol yield2smol

midas2smol: $(M2S_OBJECTS)
	$(CC) $(CFLAGS) -o $@ $(M2S_OBJECTS) -rdynamic -lz -ldl -lm -lpthread

yield2smol: $(Y2S_OBJECTS)
	$(CC) $(CFLAGS) -o $@ $(Y2S_OBJECTS) -rdynamic -lz -ldl -lm -lpthread

.c.o:
	$(CC) -c $(CFLAGS) $<

config.o:       config.c config.h midas2smol.h
grif-format.o:  grif-format.c midas2smol.h grif-format.h midas-format.h
midas-format.o: midas-format.c midas2smol.h midas-format.h
default_sort.o: default_sort.c config.h smol-format.h grif-format.h
midas2smol.o:   midas2smol.c config.h smol-format.h grif-format.h midas-format.h
reorder.o:      reorder.c midas2smol.h midas-format.h
yield-midas-format.o:   yield-midas-format.c yield-midas-format.h
yield2smol.o:   yield2smol.c smol-format.h yield-midas-format.h

#SOURCES = config.c midas2smol.c midas-format.c grif-format.c \
            reorder.c default_sort.c

clean:
	rm -f *.o midas2smol

# if there is a file called "clean", above will fail without this ...
.PHONY: clean
