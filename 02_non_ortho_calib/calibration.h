#pragma once

#include <Eigen/Core>
#include <array>
#include <vector>

namespace metro {

inline constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
inline constexpr double kArcsecToRad = kDegToRad / 3600.0;

// Axis tilt, collimation, axis offset, elevation bias, range bias.
// Angular corrections are in radians and lengths are in millimetres.
using Parameters = std::array<double, 5>;

struct RawMeasurement {
    double az;
    double el;
    double r;
};

struct CalibSample {
    RawMeasurement meas;
    Eigen::Vector3d p_ref;
};

struct FitResult {
    Parameters params{};
    double condition_number = 0.0;  // Scaled Jacobian at the zero initial guess
    int iterations = 0;
};

struct PositionError {
    double rmse_mm;
    double max_mm;
};

Eigen::Vector3d Predict(const RawMeasurement& m, const Parameters& params);
FitResult Fit(const std::vector<CalibSample>& samples);
PositionError EvaluateError(const std::vector<CalibSample>& samples, const Parameters& params);

}  // namespace metro
