To compile the full rutine, paste in the terminal:


g++ -std=c++17 -Wall -Wextra -Iinclude src/AdjointPass.cpp src/ForwardBackwardSweep.cpp src/ForwardPass.cpp src/ForwardPass.cpp src/HeaterModel.cpp src/Integrator.cpp src/main.cpp -o HeaterFBS.exe 
