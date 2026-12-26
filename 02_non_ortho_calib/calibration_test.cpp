#include "calibration.h"
#include "simulation.h"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

void Require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void Noiseless() {
    const auto training = metro::Simulate(metro::Grid::Calibration, 0, false);
    const auto test = metro::Simulate(metro::Grid::Holdout, 0, false);
    Require(training.size() == 36 && test.size() == 36, "Unexpected target count");
    for (const auto& a : training) {
        for (const auto& b : test) {
            Require(a.meas.az != b.meas.az && a.meas.el != b.meas.el && a.meas.r != b.meas.r,
                    "Nominal calibration and holdout grids overlap");
        }
    }

    const auto fit = metro::Fit(training);
    const metro::Parameters tolerances{1e-9, 1e-9, 1e-6, 1e-9, 1e-6};
    for (std::size_t i = 0; i < fit.params.size(); ++i) {
        Require(std::abs(fit.params[i] - metro::kTruth[i]) < tolerances[i],
                "Noiseless recovery failed for parameter " + std::to_string(i));
    }
    const auto error = metro::EvaluateError(test, fit.params);
    Require(error.rmse_mm < 1e-5 && error.max_mm < 1e-5, "Noiseless holdout mismatch");
}

void HeldOut() {
    // Exercise several noise realisations without relying on library-specific draws.
    for (std::uint32_t seed = 42; seed < 82; seed += 2) {
        const auto fit = metro::Fit(metro::Simulate(metro::Grid::Calibration, seed));
        const auto test = metro::Simulate(metro::Grid::Holdout, seed + 1);
        const auto before = metro::EvaluateError(test, {});
        const auto after = metro::EvaluateError(test, fit.params);
        Require(std::isfinite(before.rmse_mm) && after.rmse_mm < 0.25 * before.rmse_mm &&
                    after.max_mm <= before.max_mm && after.max_mm >= after.rmse_mm,
                "Holdout regression at calibration seed " + std::to_string(seed));
    }
}

void MustReject(const std::vector<metro::CalibSample>& samples) {
    try {
        metro::Fit(samples);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Fit accepted an invalid calibration set");
}

void InvalidInput() {
    MustReject({});
    auto samples = metro::Simulate(metro::Grid::Calibration, 42);
    MustReject(std::vector<metro::CalibSample>(36, samples.front()));
    samples.front().meas.r = std::numeric_limits<double>::quiet_NaN();
    MustReject(samples);
}

}  // namespace

int main(int argc, char** argv) try {
    const std::string test = argc == 2 ? argv[1] : "";
    if (test == "noiseless") Noiseless();
    else if (test == "held_out") HeldOut();
    else if (test == "invalid_input") InvalidInput();
    else throw std::invalid_argument("Unknown test: " + test);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
