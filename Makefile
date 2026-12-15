CXX = g++
CXXFLAGS = -O2 -Wall -std=c++17
TARGET = lorenz

all: $(TARGET)

$(TARGET): lorenz.cpp
	$(CXX) $(CXXFLAGS) lorenz.cpp -o $(TARGET)

run: $(TARGET)
	./$(TARGET)

plot: run
	gnuplot plot_lorenz.gp

clean:
	rm -f $(TARGET) *.csv plot_lorenz.gp lorenz_trajectories.png

.PHONY: all run plot clean
