#pragma once
#include "common_include.h"
#include "point.h"
#include "observation.h"
#include <ceres/ceres.h>
#include <unordered_map>
#include <array>

namespace geodetic_network_adjustment {

// 距离残差：predicted = sqrt((x1-x2)^2 + (y1-y2)^2)
struct DistanceResidual {
    DistanceResidual(double observed, double weight) : observed_(observed), weight_(weight) {}

    template <typename T>
    bool operator()(const T* const p1, const T* const p2, T* residual) const {
        T dx = p1[0] - p2[0], dy = p1[1] - p2[1];
        residual[0] = T(weight_) * (ceres::sqrt(dx * dx + dy * dy) - T(observed_));
        return true;
    }

private:
    double observed_, weight_;
};

// 角度残差：predicted 为测站点上两方向间的夹角
struct AngleResidual {
    AngleResidual(double observed, double weight) : observed_(observed), weight_(weight) {}

    template <typename T>
    bool operator()(const T* const station, const T* const from, const T* const to, T* residual) const {
        T bearing_from = ceres::atan2(from[1] - station[1], from[0] - station[0]);
        T bearing_to   = ceres::atan2(to[1] - station[1], to[0] - station[0]);
        T predicted = bearing_to - bearing_from;
        if (predicted < T(0)) predicted += T(2 * acos(-1.0)); // 因为C++没有自带π，所以用acos(-1.0)来代替π
        residual[0] = T(weight_) * (predicted - T(observed_));
        return true;
    }

private:
    double observed_, weight_;
};

class Adjuster {
public:
    Adjuster() = default;

    /// 执行平差，直接修改 points 中未知点的坐标
    bool solve(std::vector<Point>& points, std::vector<ObservationPtr>& observations);

    /// 平差报告
    const ceres::Solver::Summary& summary() const { return summary_; }

private:
    ceres::Solver::Summary summary_;
};

} // namespace geodetic_network_adjustment  