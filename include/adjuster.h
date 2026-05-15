#pragma once
#include "common_include.h"
#include "point.h"
#include "observation.h"
#include <ceres/ceres.h>
#include <unordered_map>
#include <array>

namespace geodetic_network_adjustment {

// 距离残差：将所有量统一到 mm
struct DistanceResidual {
    DistanceResidual(double observed_m, double std_error_mm)
        : observed_mm_(observed_m * 1000.0), inv_std_error_(1.0 / std_error_mm) {}

    template <typename T>
    bool operator()(const T* const p1, const T* const p2, T* residual) const { // 输入参数分别是起点坐标参数快（维度2）、终点坐标参数快（维度2）、指针（维度1）
        T dx = p1[0] - p2[0], dy = p1[1] - p2[1];
        T predicted_mm = ceres::sqrt(dx * dx + dy * dy) * T(1000.0);
        residual[0] = (predicted_mm - T(observed_mm_)) * T(inv_std_error_); // 注意残差加权！！
        return true;
    }

private:
    double observed_mm_, inv_std_error_; // 因为这两个变量都是直接从观测值中提取的，在整个平差过程中不会改变，所以可以作为成员变量
};

// 角度残差：将所有量统一到 秒
struct AngleResidual {
    AngleResidual(double observed_rad, double std_error_sec)
        : observed_sec_(observed_rad * 206265.0), inv_std_error_(1.0 / std_error_sec) {}

    template <typename T>
    bool operator()(const T* const station, const T* const from, const T* const to, T* residual) const {
        T bearing_from = ceres::atan2(from[1] - station[1], from[0] - station[0]);
        T bearing_to   = ceres::atan2(to[1] - station[1], to[0] - station[0]);
        T predicted = bearing_to - bearing_from;
        if (predicted < T(0)) predicted += T(2 * M_PI);
        T predicted_sec = predicted * T(206265.0); // 注意在计算残差时，需要将角度转换为秒
        residual[0] = (predicted_sec - T(observed_sec_)) * T(inv_std_error_); // 加权残差
        return true;
    }

private:
    double observed_sec_, inv_std_error_; // 因为这两个变量都是直接从观测值中提取的，在整个平差过程中不会改变，所以可以作为成员变量
};

class Adjuster {
public:
    Adjuster() = default;

    /*
     * 执行平差，直接修改 points 中未知点的坐标（覆盖未知点坐标的真实值）。
     * 相当于是Adjuster的主函数，用于执行整个平差计算过程。
     * 输入参数：
     * points：包含所有点的向量，其中未知点的坐标会被修改
     * observations：包含所有观测值的列表
     */ 
    bool AdjusterSolve(std::vector<Point>& points, std::vector<ObservationPtr>& observations);

    // 平差报告
    ceres::Solver::Summary summary_;
};

} // namespace geodetic_network_adjustment  