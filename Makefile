CC=gcc
CFLAGS=-Wall -Wextra -pedantic -O2

# to compile on MacOS additional flags need to be added
# G2FLAGS=-I/usr/local/include -lg2 -L/usr/local/lib -lm -lX11 -lXext -lgd

G2FLAGS=-lg2 -lm

OUTPUT=ramac

.PHONY: all clean run

all: $(OUTPUT)

$(OUTPUT): src/*.c src/*.h
	$(CC) $(CFLAGS) -o ramac src/*.c $(G2FLAGS)

clean:
	rm $(OUTPUT)

run: all
	@./$(OUTPUT) ramac.conf
