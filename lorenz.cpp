#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
using namespace std;

struct State {
    double x, y, z;
};

struct Params {
    double sigma, rho, beta;
    double t_end = 40.0;
    double dt = 0.01;
    string name;
};

State lorenz(const State& s, const Params& p) {
    State ds;
    ds.x = p.sigma * (s.y - s.x);
    ds.y = s.x * (p.rho - s.z) - s.y;
    ds.z = s.x * s.y - p.beta * s.z;
    return ds;
}

State rk4_step(const State& s, const Params& p) {
    State k1 = lorenz(s, p);

    State s2 = {s.x + 0.5*p.dt*k1.x, s.y + 0.5*p.dt*k1.y, s.z + 0.5*p.dt*k1.z};
    State k2 = lorenz(s2, p);

    State s3 = {s.x + 0.5*p.dt*k2.x, s.y + 0.5*p.dt*k2.y, s.z + 0.5*p.dt*k2.z};
    State k3 = lorenz(s3, p);

    State s4 = {s.x + p.dt*k3.x, s.y + p.dt*k3.y, s.z + p.dt*k3.z};
    State k4 = lorenz(s4, p);

    State next;
    next.x = s.x + p.dt/6.0 * (k1.x + 2*k2.x + 2*k3.x + k4.x);
    next.y = s.y + p.dt/6.0 * (k1.y + 2*k2.y + 2*k3.y + k4.y);
    next.z = s.z + p.dt/6.0 * (k1.z + 2*k2.z + 2*k3.z + k4.z);
    return next;
}

struct Result {
    vector<double> t, x, y, z;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    State final_state;
};

Result integrate(const Params& p, State s0 = {1.0, 1.0, 1.0}) {
    Result res;
    int steps = static_cast<int>(p.t_end / p.dt);

    State s = s0;
    res.xmin = res.xmax = s.x;
    res.ymin = res.ymax = s.y;
    res.zmin = res.zmax = s.z;

    for (int i = 0; i <= steps; ++i) {
        double t = i * p.dt;
        res.t.push_back(t);
        res.x.push_back(s.x);
        res.y.push_back(s.y);
        res.z.push_back(s.z);

        if (s.x < res.xmin) res.xmin = s.x;
        if (s.x > res.xmax) res.xmax = s.x;
        if (s.y < res.ymin) res.ymin = s.y;
        if (s.y > res.ymax) res.ymax = s.y;
        if (s.z < res.zmin) res.zmin = s.z;
        if (s.z > res.zmax) res.zmax = s.z;

        s = rk4_step(s, p);
    }
    res.final_state = s;
    return res;
}

void save_csv(const Result& res, const string& filename) {
    ofstream f(filename);
    f << fixed << setprecision(8);
    f << "t,x,y,z\n";
    for (size_t i = 0; i < res.t.size(); ++i) {
        f << res.t[i] << "," << res.x[i] << "," << res.y[i] << "," << res.z[i] << "\n";
    }
}

void print_analysis(const Params& p, const Result& res) {
    cout << "----------------------------------------\n";
    cout << "Параметры: σ=" << p.sigma << "  ρ=" << p.rho << "  β=" << p.beta << "\n";
    cout << "Файл: " << p.name << "\n";
    cout << "Диапазон X: [" << res.xmin << ", " << res.xmax << "]\n";
    cout << "Диапазон Y: [" << res.ymin << ", " << res.ymax << "]\n";
    cout << "Диапазон Z: [" << res.zmin << ", " << res.zmax << "]\n";
    cout << "Конечное состояние: (" 
         << res.final_state.x << ", " 
         << res.final_state.y << ", " 
         << res.final_state.z << ")\n";
}

int main(int argc, char* argv[]) {
    vector<Params> experiments;

    if (argc >= 5) {
        Params p;
        p.sigma = stod(argv[1]);
        p.rho   = stod(argv[2]);
        p.beta  = stod(argv[3]);
        p.name  = argv[4];
        if (argc >= 6) p.t_end = stod(argv[5]);
        if (argc >= 7) p.dt    = stod(argv[6]);
        experiments.push_back(p);
    } else {
        experiments = {
            {10.0, 28.0, 8.0/3.0, 40.0, 0.01, "lorenz_chaos.csv"},
            {10.0, 0.5,  8.0/3.0, 40.0, 0.01, "lorenz_stable.csv"},
            {10.0, 15.0, 8.0/3.0, 40.0, 0.01, "lorenz_two_points.csv"},
            {10.0, 24.0, 8.0/3.0, 40.0, 0.01, "lorenz_near_chaos.csv"}
        };
        cout << "Запуск стандартного набора экспериментов\n";
        cout << "(можно задать свои параметры: ./lorenz sigma rho beta filename [t_end] [dt])\n\n";
    }

    for (const auto& p : experiments) {
        Result res = integrate(p);
        save_csv(res, p.name);
        print_analysis(p, res);
    }

    ofstream gp("plot_lorenz.gp");
    gp << "set terminal pngcairo size 1400,1000\n";
    gp << "set output 'lorenz_trajectories.png'\n";
    gp << "set multiplot layout 2,2\n";
    gp << "set xlabel 'X'\nset ylabel 'Y'\nset zlabel 'Z'\n";
    gp << "set grid\nset view 60,30\nset datafile separator ','\n";
    for (const auto& p : experiments) {
        gp << "splot '" << p.name << "' every ::1 using 2:3:4 with lines lw 0.6 title '" << p.name << "'\n";
    }
    gp << "unset multiplot\n";
    gp.close();

    cout << "\nГотово. Для графиков: gnuplot plot_lorenz.gp\n";
    return 0;
}
