#include <ceres/ceres.h>
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kArcsecToRad = kPi / (180.0 * 3600.0);
constexpr double kRadToArcsec = 1.0 / kArcsecToRad;

// 激光追踪仪原始观测量：方位角 az (rad)、俯仰角 el (rad)、测距 r (mm)
struct RawMeasurement {
    double az = 0.0;
    double el = 0.0;
    double r = 0.0;
};

// 标定样本：带噪声的仪器原始读数 + 对应的标准靶标 3D 参考坐标 (mm)
struct CalibSample {
    RawMeasurement meas;
    Eigen::Vector3d p_ref;
};

// 5 参数非正交轴系几何误差前向模型（模板函数，供 Ceres 自动求导）
// params[0] = alpha : 水平轴相对竖直轴的非正交误差角 (rad)
// params[1] = beta  : 激光光束相对水平轴的视准差 / 非正交角 (rad)
// params[2] = e_off : 水平轴相对竖直轴的偏心距 (mm)
// params[3] = d_el  : 俯仰角编码器零点偏置 (rad)
// params[4] = d_r   : 激光测距零点常差 (mm)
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

    // 1. 光束在俯仰镜系下（含视准差 beta）
    const T bx = r * ceres::cos(beta);
    const T by = r * ceres::sin(beta);
    const T bz = T(0.0);

    // 2. 绕水平轴 Y 俯仰旋转 R_y(-el)（el > 0 时光束向上抬起），并叠加轴系偏心 e_off
    const T cel = ceres::cos(el);
    const T sel = ceres::sin(el);
    const T tx = cel * bx - sel * bz + e_off;
    const T ty = by;
    const T tz = sel * bx + cel * bz;

    // 3. 水平轴相对竖直轴存在非正交角 alpha（绕局部 X 轴倾斜 R_x(alpha)）
    const T ca = ceres::cos(alpha);
    const T sa = ceres::sin(alpha);
    const T nx = tx;
    const T ny = ca * ty - sa * tz;
    const T nz = sa * ty + ca * tz;

    // 4. 绕竖直轴 Z 旋转方位角 R_z(az)，变换到仪器基坐标系
    const T caz = ceres::cos(az);
    const T saz = ceres::sin(az);
    Eigen::Matrix<T, 3, 1> p_base;
    p_base[0] = caz * nx - saz * ny;
    p_base[1] = saz * nx + caz * ny;
    p_base[2] = nz;
    return p_base;
}

// Ceres 残差块：单点 3D 坐标残差 (mm)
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

// 计算整体 3D 位置误差 RMSE (mm) 和最大误差 (mm)
std::pair<double, double> EvaluateError(const std::vector<CalibSample>& samples,
                                        const double* params) {
    double sq_sum = 0.0;
    double max_err = 0.0;
    for (const auto& s : samples) {
        const Eigen::Vector3d p_pred = ForwardKinematics<double>(s.meas, params);
        const double err = (p_pred - s.p_ref).norm();
        sq_sum += err * err;
        if (err > max_err) max_err = err;
    }
    return {std::sqrt(sq_sum / static_cast<double>(samples.size())), max_err};
}

// 用中心差分构造量纲归一化雅可比矩阵，通过 SVD 检查 5 参数可观性（条件数）
double ComputeNormalizedConditionNumber(const std::vector<CalibSample>& samples,
                                        const double* params) {
    constexpr int kNumParams = 5;
    // 量纲归一化尺度：角度按 1e-4 rad (~20 arcsec)，长度按 0.1 mm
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

        for (size_t i = 0; i < samples.size(); ++i) {
            const Eigen::Vector3d f_plus = ForwardKinematics<double>(samples[i].meas, p_plus);
            const Eigen::Vector3d f_minus = ForwardKinematics<double>(samples[i].meas, p_minus);
            J.block<3, 1>(static_cast<Eigen::Index>(i * 3), j) =
                ((f_plus - f_minus) / (2.0 * h)) * scales[j];
        }
    }

    Eigen::JacobiSVD<Eigen::MatrixXd> svd(J);
    const auto& sv = svd.singularValues();
    return sv(0) / sv(kNumParams - 1);
}

}  // namespace

int main() {
    // 1. 设定“真实”的隐藏几何误差（激光追踪仪装调典型量级）
    const double true_params[5] = {
        35.0 * kArcsecToRad,   // alpha : 非正交角 35"
        -22.0 * kArcsecToRad,  // beta  : 视准差 -22"
        0.18,                  // e_off : 轴系偏心 0.18 mm (180 um)
        18.0 * kArcsecToRad,   // d_el  : 俯仰零偏 18"
        -0.12                  // d_r   : 测距零差 -0.12 mm (-120 um)
    };

    // 2. 生成标定场样本：36 个空间靶标（多方位、多俯仰、多距离，保证 5 参数全部可观）
    std::mt19937 rng(42);
    std::normal_distribution<double> noise_ang(0.0, 1.5 * kArcsecToRad);  // 测角噪声 1.5"
    std::normal_distribution<double> noise_r(0.0, 0.008);                 // 测距噪声 8 um

    std::vector<CalibSample> samples;
    const std::vector<double> az_deg_list = {0, 60, 120, 180, 240, 300};
    const std::vector<double> el_deg_list = {-25, 10, 45};
    const std::vector<double> r_mm_list   = {2000.0, 6000.0};

    for (double az_deg : az_deg_list) {
        for (double el_deg : el_deg_list) {
            for (double r_mm : r_mm_list) {
                RawMeasurement ideal_m{az_deg * kDegToRad, el_deg * kDegToRad, r_mm};
                const Eigen::Vector3d p_true = ForwardKinematics<double>(ideal_m, true_params);
                RawMeasurement noisy_m{
                    ideal_m.az + noise_ang(rng),
                    ideal_m.el + noise_ang(rng),
                    ideal_m.r  + noise_r(rng)
                };
                samples.push_back({noisy_m, p_true});
            }
        }
    }

    // 3. 标定前评估（零初始猜测）+ 雅可比可观性检查
    double est_params[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    const auto [rmse_before, max_before] = EvaluateError(samples, est_params);
    const double cond_num = ComputeNormalizedConditionNumber(samples, est_params);

    // 4. 构建 Ceres 非线性最小二乘问题（Levenberg-Marquardt）
    ceres::Problem problem;
    for (const auto& s : samples) {
        problem.AddResidualBlock(
            new ceres::AutoDiffCostFunction<NonOrthoResidual, 3, 5>(
                new NonOrthoResidual(s)),
            nullptr,
            est_params);
    }

    ceres::Solver::Options options;
    options.linear_solver_type = ceres::DENSE_QR;
    options.minimizer_progress_to_stdout = false;
    options.max_num_iterations = 50;

    ceres::Solver::Summary summary;
    ceres::Solve(options, &problem, &summary);

    // 5. 标定后评估与报表输出
    const auto [rmse_after, max_after] = EvaluateError(samples, est_params);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "=== Non-Orthogonal Laser Tracker Geometric Calibration ===\n";
    std::cout << "Samples: " << samples.size()
              << " | Normalized Jacobian Cond#: " << cond_num
              << " | Iterations: " << summary.iterations.size() - 1 << "\n\n";

    std::cout << std::left << std::setw(22) << "Parameter"
              << std::right << std::setw(14) << "True"
              << std::setw(14) << "Estimated"
              << std::setw(14) << "Residual" << "\n";
    std::cout << std::string(64, '-') << "\n";

    const char* names[5] = {
        "alpha (arcsec)", "beta  (arcsec)", "e_off (um)",
        "d_el  (arcsec)", "d_r   (um)"
    };
    const double unit_scale[5] = {kRadToArcsec, kRadToArcsec, 1000.0, kRadToArcsec, 1000.0};

    for (int i = 0; i < 5; ++i) {
        const double t_val = true_params[i] * unit_scale[i];
        const double e_val = est_params[i] * unit_scale[i];
        std::cout << std::left << std::setw(22) << names[i]
                  << std::right << std::setw(14) << t_val
                  << std::setw(14) << e_val
                  << std::setw(14) << (e_val - t_val) << "\n";
    }

    std::cout << "\n--- 3D Position Error (um) ---\n";
    std::cout << "Before calibration: RMSE = " << rmse_before * 1000.0
              << " um, Max = " << max_before * 1000.0 << " um\n";
    std::cout << "After  calibration: RMSE = " << rmse_after * 1000.0
              << " um, Max = " << max_after * 1000.0 << " um\n";
    return 0;
}
