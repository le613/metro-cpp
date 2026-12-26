#include "calibration.h"

#include <ceres/ceres.h>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace metro {
namespace {

template <typename T>
Eigen::Matrix<T, 3, 1> ForwardKinematics(const RawMeasurement& m, const T* params) {
    const T alpha = params[0];
    const T beta  = params[1];
    const T e_off = params[2];
    const T d_el  = params[3];
    const T d_r   = params[4];

    const T az = T(m.az);
    const T el = T(m.el) + d_el;
    const T r  = T(m.r)  + d_r;

    // Collimate the beam, then pitch about local Y and add the axis offset.
    const T bx = r * ceres::cos(beta);
    const T by = r * ceres::sin(beta);

    const T cel = ceres::cos(el);
    const T sel = ceres::sin(el);
    const T tx = cel * bx + e_off;
    const T ty = by;
    const T tz = sel * bx;

    // Tilt the horizontal axis about local X.
    const T ca = ceres::cos(alpha);
    const T sa = ceres::sin(alpha);
    const T nx = tx;
    const T ny = ca * ty - sa * tz;
    const T nz = sa * ty + ca * tz;

    // Rotate by azimuth to express the result in the base frame.
    const T caz = ceres::cos(az);
    const T saz = ceres::sin(az);
    Eigen::Matrix<T, 3, 1> p_base;
    p_base[0] = caz * nx - saz * ny;
    p_base[1] = saz * nx + caz * ny;
    p_base[2] = nz;
    return p_base;
}

// Cartesian residuals, in millimetres.
struct NonOrthoResidual {
    explicit NonOrthoResidual(const CalibSample& sample) : sample_(sample) {}

    template <typename T>
    bool operator()(const T* const params, T* residual) const {
        const Eigen::Matrix<T, 3, 1> p_pred = ForwardKinematics(sample_.meas, params);
        residual[0] = p_pred[0] - T(sample_.p_ref[0]);
        residual[1] = p_pred[1] - T(sample_.p_ref[1]);
        residual[2] = p_pred[2] - T(sample_.p_ref[2]);
        return true;
    }

    CalibSample sample_;
};

double ComputeNormalizedConditionNumber(const std::vector<CalibSample>& samples,
                                        const double* params) {
    constexpr int kNumParams = 5;
    // Perturb each parameter in units of 1e-4 rad or 0.1 mm.
    const double scales[kNumParams] = {1e-4, 1e-4, 0.1, 1e-4, 0.1};
    Eigen::MatrixXd J(static_cast<Eigen::Index>(samples.size() * 3), kNumParams);

    for (int j = 0; j < kNumParams; ++j) {
        double p_plus[kNumParams];
        double p_minus[kNumParams];
        std::copy(params, params + kNumParams, p_plus);
        std::copy(params, params + kNumParams, p_minus);
        const double h = scales[j] * 1e-3;
        p_plus[j] += h;
        p_minus[j] -= h;

        for (std::size_t i = 0; i < samples.size(); ++i) {
            const Eigen::Vector3d f_plus = ForwardKinematics<double>(samples[i].meas, p_plus);
            const Eigen::Vector3d f_minus = ForwardKinematics<double>(samples[i].meas, p_minus);
            J.block<3, 1>(static_cast<Eigen::Index>(i * 3), j) =
                ((f_plus - f_minus) / (2.0 * h)) * scales[j];
        }
    }

    Eigen::JacobiSVD<Eigen::MatrixXd> svd(J);
    const auto& sv = svd.singularValues();
    if (svd.rank() < kNumParams) {
        throw std::invalid_argument("Calibration grid is rank deficient at the initial guess");
    }
    return sv(0) / sv(kNumParams - 1);
}

}  // namespace

Eigen::Vector3d Predict(const RawMeasurement& m, const Parameters& params) {
    return ForwardKinematics(m, params.data());
}

PositionError EvaluateError(const std::vector<CalibSample>& samples, const Parameters& params) {
    if (samples.empty()) {
        throw std::invalid_argument("Cannot evaluate an empty sample set");
    }
    double sq_sum = 0.0;
    double max_err = 0.0;
    for (const auto& s : samples) {
        const double err = (Predict(s.meas, params) - s.p_ref).norm();
        sq_sum += err * err;
        max_err = std::max(max_err, err);
    }
    return {std::sqrt(sq_sum / static_cast<double>(samples.size())), max_err};
}

FitResult Fit(const std::vector<CalibSample>& samples) {
    if (samples.size() < 2) {
        throw std::invalid_argument("Insufficient data for a five-parameter fit");
    }
    for (const auto& s : samples) {
        if (!std::isfinite(s.meas.az) || !std::isfinite(s.meas.el) ||
            !std::isfinite(s.meas.r) || !s.p_ref.allFinite()) {
            throw std::invalid_argument("Non-finite calibration input");
        }
    }

    FitResult result;
    result.condition_number = ComputeNormalizedConditionNumber(samples, result.params.data());
    ceres::Problem problem;
    for (const auto& s : samples) {
        problem.AddResidualBlock(
            new ceres::AutoDiffCostFunction<NonOrthoResidual, 3, 5>(
                new NonOrthoResidual(s)),
            nullptr,
            result.params.data());
    }

    ceres::Solver::Options options;
    options.linear_solver_type = ceres::DENSE_QR;
    options.minimizer_progress_to_stdout = false;
    options.max_num_iterations = 50;

    ceres::Solver::Summary summary;
    ceres::Solve(options, &problem, &summary);
    if (!summary.IsSolutionUsable() || summary.termination_type != ceres::CONVERGENCE) {
        throw std::runtime_error(summary.BriefReport());
    }
    result.iterations = static_cast<int>(summary.iterations.size()) - 1;
    return result;
}

}  // namespace metro
