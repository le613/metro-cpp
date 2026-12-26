#include "calibration.h"
#include "simulation.h"

#include <exception>
#include <iomanip>
#include <iostream>
#include <string>

namespace {

void Report(const char* label, const std::vector<metro::CalibSample>& samples,
            const metro::Parameters& params) {
    const auto before = metro::EvaluateError(samples, {});
    const auto after = metro::EvaluateError(samples, params);
    std::cout << "\n" << label << " (" << samples.size() << " targets, um)\n"
              << "  RMSE: " << before.rmse_mm * 1000 << " -> " << after.rmse_mm * 1000 << "\n"
              << "  Max:  " << before.max_mm * 1000 << " -> " << after.max_mm * 1000 << "\n";
}

}  // namespace

int main() try {
    const auto calibration = metro::Simulate(metro::Grid::Calibration, 42);
    const auto fit = metro::Fit(calibration);
    const auto holdout = metro::Simulate(metro::Grid::Holdout, 43);

    std::cout << std::fixed << std::setprecision(2)
              << "Laser tracker calibration | synthetic data\n"
              << "Scaled Jacobian condition number: " << fit.condition_number
              << " | Iterations: " << fit.iterations << "\n\n";
    std::cout << std::left << std::setw(22) << "Parameter"
              << std::right << std::setw(14) << "True"
              << std::setw(14) << "Estimated"
              << std::setw(14) << "Est. - true" << "\n";
    std::cout << std::string(64, '-') << "\n";

    const char* names[] = {"alpha (arcsec)", "beta  (arcsec)", "e_off (um)",
                           "d_el  (arcsec)", "d_r   (um)"};
    constexpr double to_arcsec = 1.0 / metro::kArcsecToRad;
    const double scale[] = {to_arcsec, to_arcsec, 1000.0, to_arcsec, 1000.0};
    for (std::size_t i = 0; i < fit.params.size(); ++i) {
        const double truth = metro::kTruth[i] * scale[i];
        const double estimate = fit.params[i] * scale[i];
        std::cout << std::left << std::setw(22) << names[i]
                  << std::right << std::setw(14) << truth
                  << std::setw(14) << estimate
                  << std::setw(14) << (estimate - truth) << "\n";
    }

    Report("Calibration", calibration, fit.params);
    Report("Held out", holdout, fit.params);
    return 0;
} catch (const std::exception& e) {
    std::cerr << "Calibration failed: " << e.what() << "\n";
    return 1;
}
