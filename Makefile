# Compiler settings
FC = gfortran
CC = g++
PYTHON_CONFIG = python3-config
PYTHON_INC = $(shell $(PYTHON_CONFIG) --includes)
PYTHON_LIBS = $(shell $(PYTHON_CONFIG) --ldflags)
PYBIND11_INC = $(shell python3 -m pybind11 --includes)

# Paths
SRC_DIR = src
BUILD_DIR = build
TARGET = gext.so

# Source files
F90_SRCS = $(wildcard $(SRC_DIR)/*.f90)
CPP_SRC = $(SRC_DIR)/gext.cpp
F90_OBJS = $(patsubst $(SRC_DIR)/%.f90,$(BUILD_DIR)/%.o,$(F90_SRCS))

# Flags
#FFLAGS = -O2 -fPIC -J$(BUILD_DIR)
FFLAGS = -Og -Wall -fPIC -fcheck=all -fbacktrace -J$(BUILD_DIR)
CXXFLAGS = -Wall -O2 -fPIC -std=c++17 $(PYTHON_INC) $(PYBIND11_INC)

LIBS = -llapack -lblas

.PHONY: all clean

all: $(TARGET)

# Build directory
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

build/gext.o: src/gext.f90 $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

build/gext_c_interface.o: src/gext_c_interface.f90 build/gext.o
	$(FC) $(FFLAGS) -Ibuild -c $< -o $@

# Build the shared object
$(TARGET): $(F90_OBJS) $(CPP_SRC)
	$(CC) $(CXXFLAGS) -shared -o $@ $(CPP_SRC) $(F90_OBJS) $(PYTHON_LIBS) $(LIBS)

clean:
	rm -rf $(BUILD_DIR) *.so
