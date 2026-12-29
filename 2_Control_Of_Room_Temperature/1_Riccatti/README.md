To compile de full routine, paste in the terminal

g++ -std=c++17 -Wall -Wextra -Iinclude src/HeaterModel.cpp src/Integrator.cpp src/LQRController.cpp src/main.cpp src/Riccati.cpp src/CostFunction.cpp -o HeaterRiccati.exe      
