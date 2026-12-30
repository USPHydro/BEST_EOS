CXX ?= g++
# A conda environment sets CXXFLAGS without OpenMP, so these are added to it
override CXXFLAGS += -O3 -std=c++17 -Wall -Wextra -fopenmp

../EoS_Q5: main.cpp eos_q5.h table_q5.h
	$(CXX) $(CXXFLAGS) main.cpp -o ../EoS_Q5

clean:
	rm -f ../EoS_Q5
