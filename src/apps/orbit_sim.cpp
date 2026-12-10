// Simulation engine for the interactive simulator (scripts/simulator.py calls this program).
//   orbit_sim --method RK4 --dt 0.25 --years 10 --bodies Jupiter,Saturn --out results/csv/sim_run.csv
// Sun and Mars are always included; --bodies adds planets (or "none").
// Output CSV: day, Mars barycentric x y z [AU], Mars error vs JPL [km], relative energy error of the system.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "solar_system.h"

namespace {

struct Options {
    Method method = Method::RK4;
    double dt = 0.25, years = 10;
    std::vector<std::string> extra;
    std::string out = result_path("sim_run.csv");
};

bool parse_args(int argc, char** argv, Options& o) {
    if (argc % 2 == 0) return false;                     // every option needs a value
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string key = argv[i], val = argv[i + 1];
        if (key == "--method") { if (!parse_method(val, o.method)) return false; }
        else if (key == "--dt") o.dt = std::stod(val);
        else if (key == "--years") o.years = std::stod(val);
        else if (key == "--out") o.out = val;
        else if (key == "--bodies") {
            std::stringstream ss(val);
            std::string b;
            while (std::getline(ss, b, ','))
                if (!b.empty() && b != "none") o.extra.push_back(b);
        } else return false;
    }
    // dt must divide one day so that we can output one row per day
    double per_day = 1.0 / o.dt;
    return o.dt > 0 && o.dt <= 1 && std::abs(per_day - std::round(per_day)) < 1e-9 && o.years > 0 && o.years <= 30;
}

}  // namespace

int main(int argc, char** argv) try {
    Options opt;
    if (!parse_args(argc, argv, opt)) {
        std::fprintf(stderr,
                     "usage: orbit_sim --method Euler|RK2|RK4|Verlet --dt <1/2^k day, <= 1> --years <1..30>\n"
                     "                 --bodies Jupiter,Saturn,EarthMoon,Venus,Mercury,Uranus,Neptune|none --out file.csv\n");
        return 1;
    }
    std::vector<std::string> names = {"Sun", "Mars"};
    names.insert(names.end(), opt.extra.begin(), opt.extra.end());
    SolarSystem sys(names);
    Ephemeris truth = read_ephemeris(data_path("mars_bary_daily.csv"));

    int days = static_cast<int>(std::lround(opt.years * 365.25));
    double E0 = sys.total_energy();
    CsvWriter out(opt.out, "day,x_au,y_au,z_au,err_km,dE_rel");
    auto t0 = std::chrono::steady_clock::now();
    for (int d = 0; d <= days; ++d) {
        if (d > 0) sys.advance(opt.method, opt.dt, 1.0);
        const Vec3<double>& r = sys.position("Mars");
        double err = d < static_cast<int>(truth.r.size()) ? (r - truth.r[d]).norm() * phys::AU_KM : NAN;
        out.row({double(d), r.x(), r.y(), r.z(), err, (sys.total_energy() - E0) / std::abs(E0)});
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s dt=%g day, %zu bodies, %d days simulated in %.3f s\n", method_name(opt.method), opt.dt,
                names.size(), days, secs);
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
