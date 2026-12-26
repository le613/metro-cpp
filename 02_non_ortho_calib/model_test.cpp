#include "calibration.h"

#include <Eigen/Geometry>
#include <iomanip>
#include <iostream>

int main() {
    using Eigen::AngleAxisd;
    using Eigen::Vector3d;
    using metro::Parameters;
    using metro::RawMeasurement;

    constexpr double half_pi = 1.5707963267948966;
    constexpr double tolerance_mm = 1e-9;
    int failures = 0;
    auto check = [&](const char* label, const RawMeasurement& m, const Parameters& p,
                     const Vector3d& expected) {
        const Vector3d actual = metro::Predict(m, p);
        if (!actual.allFinite() || !expected.allFinite() ||
            (actual - expected).norm() > tolerance_mm) {
            std::cerr << std::setprecision(16) << label << " failed for az=" << m.az << ", el=" << m.el
                      << ", r=" << m.r << " mm: expected [" << expected.transpose()
                      << "], got [" << actual.transpose() << "] mm\n";
            ++failures;
        }
    };

    check("Zero angles", {0, 0, 100}, {}, {100, 0, 0});
    check("Positive azimuth", {half_pi, 0, 100}, {}, {0, 100, 0});
    check("Negative elevation", {0, -half_pi, 100}, {}, {0, 0, -100});
    check("Offset and range bias", {0, half_pi, 100}, {0, 0, 2, 0, -3}, {2, 0, 97});

    const RawMeasurement points[] = {
        {0.3, -0.4, 1200}, {-1.2, 0.7, 4000}, {2.5, 0.1, 8500}
    };
    const Parameters cases[] = {
        {0.012, -0.009, 0.5, -0.007, 0.3},
        {-0.008, 0.005, -0.2, 0.006, -0.4}
    };
    for (const auto& p : cases) {
        const auto [tilt, collimation, offset, elevation_bias, range_bias] = p;
        for (const auto& m : points) {
            // Build the ray and rotate it through the instrument frames.
            const auto yaw = AngleAxisd(m.az, Vector3d::UnitZ()).toRotationMatrix();
            const auto roll = AngleAxisd(tilt, Vector3d::UnitX()).toRotationMatrix();
            const auto pitch = AngleAxisd(-m.el - elevation_bias, Vector3d::UnitY())
                                   .toRotationMatrix();
            const auto beam = AngleAxisd(collimation, Vector3d::UnitZ()).toRotationMatrix();
            const Vector3d ray = (m.r + range_bias) * Vector3d::UnitX();
            const Vector3d pivot = offset * Vector3d::UnitX();
            check("Composite geometry", m, p, yaw * roll * (pivot + pitch * beam * ray));
        }
    }
    return failures == 0 ? 0 : 1;
}
