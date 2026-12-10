#include <iostream>
#include <memory>
#include <Eigen/Dense>
#include <opencv2/opencv.hpp>
#include <ceres/ceres.h>

struct CostFunctor {
    template <typename T>
    bool operator()(const T* const x, T* residual) const {
        residual[0] = T(10.0) - x[0];
        return true;
    }
};

int main() {
    // 1. Modern C++17 & Eigen
    auto p = std::make_unique<Eigen::Vector3d>(1.0, 2.0, 3.0);
    std::cout << "[Eigen]  norm = " << p->norm() << "\n";

    // 2. OpenCV
    cv::Mat img = cv::Mat::zeros(100, 100, CV_8UC1);
    std::cout << "[OpenCV] version = " << CV_VERSION
              << ", img = " << img.cols << "x" << img.rows << "\n";

    // 3. Ceres Solver
    double x = 0.5;
    ceres::Problem problem;
    problem.AddResidualBlock(
        new ceres::AutoDiffCostFunction<CostFunctor, 1, 1>(new CostFunctor),
        nullptr, &x);
    ceres::Solver::Options options;
    options.minimizer_progress_to_stdout = false;
    ceres::Solver::Summary summary;
    ceres::Solve(options, &problem, &summary);
    std::cout << "[Ceres]  x: 0.5 -> " << x << "\n";
    return 0;
}
