#pragma once

#include "calibration.h"

#include <cstdint>
#include <random>

namespace metro {

inline constexpr Parameters kTruth{
    35.0 * kArcsecToRad, -22.0 * kArcsecToRad, 0.18, 18.0 * kArcsecToRad, -0.12
};

enum class Grid { Calibration, Holdout };

// The two grids share no nominal azimuths, elevations or ranges.
inline std::vector<CalibSample> Simulate(Grid grid, std::uint32_t seed, bool noisy = true) {
    const bool holdout = grid == Grid::Holdout;
    const std::array<double, 3> elevations = holdout ? std::array{-15., 0., 30.}
                                                     : std::array{-25., 10., 45.};
    const std::array<double, 2> ranges = holdout ? std::array{3000., 5000.}
                                                : std::array{2000., 6000.};
    std::mt19937 rng(seed);
    std::normal_distribution<double> angle_noise(0.0, 1.5 * kArcsecToRad);
    std::normal_distribution<double> range_noise(0.0, 0.008);

    std::vector<CalibSample> samples;
    for (int i = 0; i < 6; ++i) {
        const double az = (60.0 * i + (holdout ? 30.0 : 0.0)) * kDegToRad;
        for (double el : elevations) {
            for (double r : ranges) {
                RawMeasurement m{az, el * kDegToRad, r};
                const auto reference = Predict(m, kTruth);
                if (noisy) {
                    m.az += angle_noise(rng);
                    m.el += angle_noise(rng);
                    m.r += range_noise(rng);
                }
                samples.push_back({m, reference});
            }
        }
    }
    return samples;
}

}  // namespace metro
