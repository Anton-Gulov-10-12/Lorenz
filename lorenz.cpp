#include <iostream>
#include <fstream>
using namespace std;

void step(double& x, double& y, double& z, double sigma, double rho, double beta, double dt) {
    double dx1 = sigma * (y - x);
    double dy1 = x * (rho - z) - y;
    double dz1 = x * y - beta * z;

    double dx2 = sigma * ((y + 0.5*dt*dy1) - (x + 0.5*dt*dx1));
    double dy2 = (x + 0.5*dt*dx1) * (rho - (z + 0.5*dt*dz1)) - (y + 0.5*dt*dy1);
    double dz2 = (x + 0.5*dt*dx1) * (y + 0.5*dt*dy1) - beta * (z + 0.5*dt*dz1);

    double dx3 = sigma * ((y + 0.5*dt*dy2) - (x + 0.5*dt*dx2));
    double dy3 = (x + 0.5*dt*dx2) * (rho - (z + 0.5*dt*dz2)) - (y + 0.5*dt*dy2);
    double dz3 = (x + 0.5*dt*dx2) * (y + 0.5*dt*dy2) - beta * (z + 0.5*dt*dz2);

    double dx4 = sigma * ((y + dt*dy3) - (x + dt*dx3));
    double dy4 = (x + dt*dx3) * (rho - (z + dt*dz3)) - (y + dt*dy3);
    double dz4 = (x + dt*dx3) * (y + dt*dy3) - beta * (z + dt*dz3);

    x += dt/6.0 * (dx1 + 2*dx2 + 2*dx3 + dx4);
    y += dt/6.0 * (dy1 + 2*dy2 + 2*dy3 + dy4);
    z += dt/6.0 * (dz1 + 2*dz2 + 2*dz3 + dz4);
}

void solve(double sigma, double rho, double beta, string name) {
    ofstream file(name);
    file << "t,x,y,z\n";

    double x = 1.0, y = 1.0, z = 1.0;
    double dt = 0.01;
    double t_end = 40.0;
    int n = t_end / dt;

    for (int i = 0; i <= n; i++) {
        file << i*dt << "," << x << "," << y << "," << z << "\n";
        step(x, y, z, sigma, rho, beta, dt);
    }
    file.close();
    cout << "saved " << name << endl;
}

int main() {
    solve(10, 28, 8.0/3.0, "lorenz_chaos.csv");
    solve(10, 0.5, 8.0/3.0, "lorenz_stable.csv");
    solve(10, 15, 8.0/3.0, "lorenz_two_points.csv");
    solve(10, 24, 8.0/3.0, "lorenz_near_chaos.csv");

    ofstream gp("plot_lorenz.gp");
    gp << "set terminal pngcairo size 1400,1000\n";
    gp << "set output 'lorenz_trajectories.png'\n";
    gp << "set multiplot layout 2,2\n";
    gp << "set xlabel 'X'\nset ylabel 'Y'\nset zlabel 'Z'\n";
    gp << "set grid\nset view 60,30\n";
    gp << "set datafile separator ','\n";
    gp << "splot 'lorenz_chaos.csv' every ::1 using 2:3:4 with lines lw 0.6 title 'rho=28'\n";
    gp << "splot 'lorenz_stable.csv' every ::1 using 2:3:4 with lines lw 1.2 title 'rho=0.5'\n";
    gp << "splot 'lorenz_two_points.csv' every ::1 using 2:3:4 with lines lw 0.8 title 'rho=15'\n";
    gp << "splot 'lorenz_near_chaos.csv' every ::1 using 2:3:4 with lines lw 0.6 title 'rho=24'\n";
    gp << "unset multiplot\n";
    gp.close();

    return 0;
}