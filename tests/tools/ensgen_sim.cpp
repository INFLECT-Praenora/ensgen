// Test tool: reads a model in EnsGen export form, then either prints its canonical export or simulates it.
//
//   ensgen_sim export MODEL.ant                         canonical export to stdout
//   ensgen_sim simulate MODEL.ant T_END N [RTOL ATOL]   CSV: time and every species at N+1 evenly spaced times
//
// Used by tests/crosscheck/check_models_roadrunner.py to compare EnsGen with libRoadRunner.
#include "engine.hpp"
#include "export.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>

using namespace ensgen;

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: ensgen_sim export MODEL.ant | simulate MODEL.ant T_END N [RTOL ATOL]\n");
        return 2;
    }
    std::string cmd = argv[1], path = argv[2];
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        std::fprintf(stderr, "cannot open %s\n", path.c_str());
        return 1;
    }
    std::stringstream ss;
    ss << f.rdbuf();
    Model m;
    Status st = import_antimony(ss.str(), path, m);
    if (!st.ok()) {
        std::fprintf(stderr, "%s\n", st.message.c_str());
        return 1;
    }
    if (cmd == "export") {
        std::fputs(export_antimony(m).c_str(), stdout);
        return 0;
    }
    if (cmd != "simulate" || argc < 5) {
        std::fprintf(stderr, "unknown command or missing arguments\n");
        return 2;
    }
    const double t_end = std::atof(argv[3]);
    const int n = std::atoi(argv[4]);
    SimOptions opt;
    opt.rtol = argc > 5 ? std::atof(argv[5]) : 1e-10;
    opt.atol = argc > 6 ? std::atof(argv[6]) : 1e-12;
    opt.max_steps = 1000000;
    std::vector<double> times, y0, out;
    for (int k = 0; k <= n; ++k) times.push_back(t_end * k / n);
    for (const auto& s : m.species) y0.push_back(s.initial);
    Integrator integ;
    SimResult r = integ.simulate(m, y0, 0.0, times, out, opt);
    if (!r.ok()) {
        std::fprintf(stderr, "simulation failed: %s at t = %g\n", sim_status_name(r.status), r.t_fail);
        return 1;
    }
    std::printf("time");
    for (const auto& s : m.species) std::printf(",%s", s.id.c_str());
    std::printf("\n");
    for (size_t k = 0; k < times.size(); ++k) {
        std::printf("%.17g", times[k]);
        for (size_t i = 0; i < m.species.size(); ++i) std::printf(",%.17g", out[k * m.species.size() + i]);
        std::printf("\n");
    }
    return 0;
}
