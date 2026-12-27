ifeq ($(OS),Windows_NT)
    detected_OS := Windows
else
    detected_OS := $(shell uname -s)
endif

CXX := g++
ifeq ($(detected_OS),Windows)
    CXX := g++
    CXXFLAGS := --std=c++20 -O3 -march=native -mtune=native -ffast-math -funroll-loops -flto -Wall -Iinclude
else
    CXXFLAGS := --std=c++20 -O3 -march=native -mtune=native -ffast-math -funroll-loops -flto -Wall -Iinclude
endif

SRC := main.cpp src/ga.cpp src/utils.cpp src/parser.cpp
TARGET := main
OBJ := $(SRC:.cpp=.o)

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $^

clean:
ifeq ($(detected_OS),Windows)
	del /f /q $(OBJ) $(TARGET).exe
else
	rm -f $(TARGET)
# rm -f $(OBJ) $(TARGET)
endif

.PHONY: all clean
