// Q2. Does Kepler's third law T^2 ~ a^3 come out of real planet data? (lecture 4 Drill 2: log LSM)
// T = 2 pi / sqrt(GM) * a^1.5  ->  log T = 1.5 log a + log(2 pi / sqrt(GM))
// A straight-line LSM on (log a, log T) gives the exponent k (theory 1.5) and, from the intercept, GM of the Sun.
// Input : data/planets_factsheet.csv (NASA Planetary Fact Sheet, https://nssdc.gsfc.nasa.gov/planetary/factsheet/)
// Output: results/csv/q2_kepler3.csv (per planet), results/csv/q2_summary.csv
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "lsm.h"

int main() try {
    std::vector<std::string> names;
    std::vector<double> loga, logT;
    for (const auto& row : read_csv_text(data_path("planets_factsheet.csv"))) {   // planet, a [10^6 km], T [day]
        double a_au = std::stod(row.at(1)) * 1e6 / phys::AU_KM;                    // 10^6 km -> AU
        names.push_back(row.at(0));
        loga.push_back(std::log10(a_au));
        logT.push_back(std::log10(std::stod(row.at(2))));
    }

    Eigen::VectorXd c = polyfit(loga, logT, 1);               // logT = c0 + c1 log a
    double k = c(1), c0 = c(0);
    // intercept: log10(2 pi / sqrt(GM)) -> GM = (2 pi / 10^c0)^2  [AU^3 / day^2]
    double gm_fit = std::pow(2 * phys::PI / std::pow(10.0, c0), 2);

    CsvWriter per(result_path("q2_kepler3.csv"), "planet,log10_a_au,log10_T_day,fit_log10_T,residual");
    double ss = 0;
    for (size_t i = 0; i < names.size(); ++i) {
        double fit = c0 + k * loga[i];
        ss += (logT[i] - fit) * (logT[i] - fit);
        per.row_tagged(names[i], {loga[i], logT[i], fit, logT[i] - fit});
    }
    double rms = std::sqrt(ss / names.size());

    // Same fit with the exponent fixed at 1.5 (theory) -> only GM is estimated
    double sum = 0;
    for (size_t i = 0; i < names.size(); ++i) sum += logT[i] - 1.5 * loga[i];
    double gm_fixed = std::pow(2 * phys::PI / std::pow(10.0, sum / names.size()), 2);

    CsvWriter sum_out(result_path("q2_summary.csv"), "quantity,value,reference,rel_error");
    sum_out.row_tagged("exponent_k", {k, 1.5, (k - 1.5) / 1.5});
    sum_out.row_tagged("GM_sun_free_fit", {gm_fit, phys::GM_SUN, (gm_fit - phys::GM_SUN) / phys::GM_SUN});
    sum_out.row_tagged("GM_sun_k_fixed_1.5", {gm_fixed, phys::GM_SUN, (gm_fixed - phys::GM_SUN) / phys::GM_SUN});
    sum_out.row_tagged("rms_residual_log10T", {rms, 0, 0});

    std::printf("log T = %.6f log a + %.6f   (theory slope 1.5, error %.4f %%)\n", k, c0, (k - 1.5) / 1.5 * 100);
    std::printf("GM_sun from intercept  : %.6e AU^3/day^2 (DE440 %.6e, error %.3f %%)\n", gm_fit, phys::GM_SUN,
                (gm_fit - phys::GM_SUN) / phys::GM_SUN * 100);
    std::printf("GM_sun with k fixed 1.5: %.6e AU^3/day^2 (error %.3f %%)\n", gm_fixed,
                (gm_fixed - phys::GM_SUN) / phys::GM_SUN * 100);
    std::printf("RMS residual of log10 T: %.2e\n", rms);
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
