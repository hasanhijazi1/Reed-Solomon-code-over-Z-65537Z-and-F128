# Compiler and flags
CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2

# Executable names
EXEC1 = reedSolomon
EXEC2 = simulation

# Source files for each executable
SRC1 = reedSolomon_Test.c encoder.c decoder.c f65537.c poly_operations.c
SRC2 = simulation_Test.c encoder.c decoder.c f65537.c poly_operations.c

# Object files for each executable
OBJ1 = $(SRC1:.c=.o)
OBJ2 = $(SRC2:.c=.o)

# Default target
all: $(EXEC1) $(EXEC2)

# Rule to build reed_solomon
$(EXEC1): $(OBJ1)
	$(CC) $(CFLAGS) -o $@ $^

# Rule to build simulation
$(EXEC2): $(OBJ2)
	$(CC) $(CFLAGS) -o $@ $^

# Pattern rule for compiling .c to .o
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Clean up build artifacts
clean:
	rm -f *.o $(EXEC1) $(EXEC2)

.PHONY: all clean
