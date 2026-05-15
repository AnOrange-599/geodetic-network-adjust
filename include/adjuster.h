#pragma once
#include "common_include.h"
#include "point.h"
#include "observation.h"
#include <ceres/ceres.h>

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

// 手动求导的距离代价函数（SizedCostFunction 形式，替代上面的 AutoDiff 包装）
class DistanceCostFunction : public ceres::SizedCostFunction<1 /*残差维数*/, 2 /*参数块1维数*/, 2 /*参数块2维数*/> {
public:
    DistanceCostFunction(double observed_m, double std_error_mm)
        : observed_mm_(observed_m * 1000.0), inv_std_error_(1.0 / std_error_mm) {}

    virtual ~DistanceCostFunction() {}

    /**
     * parameters[0] = point1 [x, y],  parameters[1] = point2 [x, y]
     * residuals[0] = 加权残差
     * jacobians[0] = ∂r/∂p1 (1×2),  jacobians[1] = ∂r/∂p2 (1×2)，2个都是1行2列的矩阵，拼接起来是1行4列
     * 注意jacobians是二维数组
     */ 
    virtual bool Evaluate(double const* const* parameters,
                          double* residuals,
                          double** jacobians) const {
        const double* p1 = parameters[0];
        const double* p2 = parameters[1];

        double dx = p1[0] - p2[0];
        double dy = p1[1] - p2[1];
        double D = std::sqrt(dx * dx + dy * dy);  // 两点距离（m）

        double predicted_mm = D * 1000.0;
        residuals[0] = (predicted_mm - observed_mm_) * inv_std_error_;

        if (jacobians != nullptr) {
            if (D < 1e-12) {
                if (jacobians[0] != nullptr) { jacobians[0][0] = 0.0; jacobians[0][1] = 0.0; }
                if (jacobians[1] != nullptr) { jacobians[1][0] = 0.0; jacobians[1][1] = 0.0; }
            } else {
                double J_base = 1000.0 * inv_std_error_ / D;
                // 注意不是jacobians[0] != nullptr && jacobians[1] != nullptr。因为Ceres中，对于固定参数的处理（不需要参与优化，没有偏导数值），不是赋值为0，而是直接赋值为nullptr
                if (jacobians[0] != nullptr) { // 对第1个参数块的偏导
                    jacobians[0][0] = J_base * dx;   // ∂r/∂x1
                    jacobians[0][1] = J_base * dy;   // ∂r/∂y1
                }
                if (jacobians[1] != nullptr) {
                    jacobians[1][0] = -J_base * dx;  // ∂r/∂x2
                    jacobians[1][1] = -J_base * dy;  // ∂r/∂y2
                }
            }
        }
        return true;
    }

private:
    double observed_mm_;
    double inv_std_error_;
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

// 手动求导的角度代价函数
class AngleCostFunction : public ceres::SizedCostFunction<1, 2, 2, 2> {
public:
    AngleCostFunction(double observed_rad, double std_error_sec)
        : observed_sec_(observed_rad * 206265.0), inv_std_error_(1.0 / std_error_sec) {}

    virtual ~AngleCostFunction() {}

    /*
    θ_from = atan2(yf-ys, xf-xs)
    θ_to   = atan2(yt-ys, xt-xs)
    θ = θ_to - θ_from  (normalized to [0, 2π))
    r = (θ·206265 - observed_sec) · inv_std_error

    偏导: ∂atan2(y,x)/∂x = -y/D²,  ∂atan2(y,x)/∂y = x/D²
    θ = θ_to - θ_from
    ∂θ/∂S = (dy_to/D_to² - dy_from/D_from²,  -dx_to/D_to² + dx_from/D_from²)
    ∂θ/∂F = (dy_from/D_from²,                 -dx_from/D_from²)
    ∂θ/∂T = (-dy_to/D_to²,                     dx_to/D_to²)
    */
    virtual bool Evaluate(double const* const* parameters,
                          double* residuals,
                          double** jacobians) const {
        const double* S = parameters[0];  // station
        const double* F = parameters[1];  // from
        const double* T = parameters[2];  // to

        double dx_from = F[0] - S[0], dy_from = F[1] - S[1];
        double dx_to   = T[0] - S[0], dy_to   = T[1] - S[1];

        double D_from2 = dx_from * dx_from + dy_from * dy_from;
        double D_to2   = dx_to * dx_to + dy_to * dy_to;

        double inv_D_from2 = (D_from2 < 1e-12) ? 0.0 : 1.0 / D_from2;
        double inv_D_to2   = (D_to2 < 1e-12)   ? 0.0 : 1.0 / D_to2;

        double bearing_from = std::atan2(dy_from, dx_from);
        double bearing_to   = std::atan2(dy_to, dx_to);

        double angle = bearing_to - bearing_from;
        if (angle < 0) angle += 2 * M_PI;

        double predicted_sec = angle * 206265.0;
        residuals[0] = (predicted_sec - observed_sec_) * inv_std_error_;

        if (jacobians != nullptr) {
            double k = 206265.0 * inv_std_error_;

            // ∂θ/∂station
            if (jacobians[0] != nullptr) {
                jacobians[0][0] = k * (dy_to * inv_D_to2 - dy_from * inv_D_from2);  // ∂r/∂Sx
                jacobians[0][1] = k * (dx_from * inv_D_from2 - dx_to * inv_D_to2);  // ∂r/∂Sy
            }
            // ∂θ/∂from: θ_to 不含 from → 仅 -θ_from
            if (jacobians[1] != nullptr) {
                jacobians[1][0] = k * (dy_from * inv_D_from2);   // ∂r/∂Fx
                jacobians[1][1] = k * (-dx_from * inv_D_from2);  // ∂r/∂Fy
            }
            // ∂θ/∂to: θ_from 不含 to → 仅 θ_to
            if (jacobians[2] != nullptr) {
                jacobians[2][0] = k * (-dy_to * inv_D_to2);  // ∂r/∂Tx
                jacobians[2][1] = k * (dx_to * inv_D_to2);   // ∂r/∂Ty
            }
        }
        return true;
    }

private:
    double observed_sec_;
    double inv_std_error_;
};

// 记录每个残差块的 CostFunction 及其关联的点 ID
struct CostFunctionRecord {
    ceres::CostFunction* cost; // 残差函数，包含具体的参数快和残差
    std::vector<std::string> pt_ids;  // 距离: {from, to}; 角度: {station, from, to}
};

class Adjuster {
public:
    Adjuster() = default;

    /*
     * 自动求导实现平差的版本
     */
    bool AdjusterSolveAutoDiff(std::vector<Point>& points, std::vector<ObservationPtr>& observations);

    /*
     * 手动求导实现平差的版本
    */
    bool AdjusterSolveEvaluate(std::vector<Point>& points,
                                std::vector<ObservationPtr>& observations);

    /*
     * 平差后评估报告：计算冗余数 rᵢ、验后单位权中误差 σ₀、测量总费用，
     * 填充 mean_redundancy_ / min_redundancy_ / posterior_sigma_mm_ / total_cost_，
     * 返回格式化的报告字符串。
     * 必须在 AdjusterSolveEvaluate 调用之后、Problem 析构前调用（cost 指针仍有效）。
    */
    std::string report(const std::vector<Point>& points,
                       const std::vector<ObservationPtr>& observations);

    // 平差报告
    ceres::Solver::Summary summary_;
    std::string reliability_report_;

    // 可靠性指标（由 report 在 Solve 内部填充）
    double mean_redundancy_ = 0.0;
    double min_redundancy_ = 2.0;
    // 精度指标
    double posterior_sigma_mm_ = 0.0;  // 验后单位权中误差 (mm)
    // 费用指标
    double total_cost_ = 0.0;          // 测量总费用（RMB）

    // 存储每次调用 AdjusterSolveEvaluate 时构建的 CostFunction 记录
    std::vector<CostFunctionRecord> costRecords_;
};

} // namespace geodetic_network_adjustment  