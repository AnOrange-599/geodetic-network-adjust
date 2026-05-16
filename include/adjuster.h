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

    // 一定要使用模板！方便后续自动求导使用。
    template <typename T>
    bool operator()(const T* const p1, const T* const p2, T* residual) const { // 输入参数分别是起点坐标参数块（维度2）、终点坐标参数块（维度2）、指针（维度1）
        T dx = p1[0] - p2[0], dy = p1[1] - p2[1];
        T predicted_mm = ceres::sqrt(dx * dx + dy * dy) * T(1000.0);
        residual[0] = (predicted_mm - T(observed_mm_)) * T(inv_std_error_); // 注意残差加权！！
        return true;
    }

    // 因为这两个变量都是直接从观测值中提取的，在整个平差过程中不会改变，所以可以作为成员变量
    double observed_mm_, inv_std_error_;
};

// 手动求导的距离代价函数（SizedCostFunction 形式，替代上面的 AutoDiff 包装）
class DistanceCostFunction : public ceres::SizedCostFunction<1 /*残差维数*/, 2 /*参数块1维数*/, 2 /*参数块2维数*/> {
public:
    DistanceCostFunction(double observed_m, double std_error_mm)
        : observed_mm_(observed_m * 1000.0), inv_std_error_(1.0 / std_error_mm) {}
    virtual ~DistanceCostFunction() {}
    /*
    计算距离残差
    输入参数：
    - parameters：包含起点坐标参数块（维度2）、终点坐标参数块（维度2）的二维数组。尤其要注意，使用的时候，参数块的顺序要与Evaluate的函数声明保持一致！
    - residuals：存储计算得到的距离残差，是数组指针类型，但这里就是单元素数组
    - jacobians：局部雅可比矩阵，二维数组在内存中连续存储，所以可以直接在大矩阵中拼接为一行
    */
    virtual bool Evaluate(double const* const* parameters,
                          double* residuals,
                          double** jacobians) const;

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

    // 因为这两个变量都是直接从观测值中提取的，在整个平差过程中不会改变，所以可以作为成员变量
    double observed_sec_, inv_std_error_;
};

// 手动求导的角度代价函数
class AngleCostFunction : public ceres::SizedCostFunction<1, 2, 2, 2> {
public:
    AngleCostFunction(double observed_rad, double std_error_sec)
        : observed_sec_(observed_rad * 206265.0), inv_std_error_(1.0 / std_error_sec) {}
    virtual ~AngleCostFunction() {}
    virtual bool Evaluate(double const* const* parameters,
                          double* residuals,
                          double** jacobians) const;

    double observed_sec_;
    double inv_std_error_;
};

// 记录每个残差块的 CostFunction 及其关联的点 ID
struct CostFunctionRecord {
    ceres::CostFunction* cost; // 残差函数，包含具体的参数块和残差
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
     * AdjusterSolveEvaluate 平差后评估报告：计算冗余数 rᵢ、验后单位权中误差 σ₀、测量总费用，
     * 填充 mean_redundancy_ / min_redundancy_ / posterior_sigma_mm_ / total_cost_，
     * 返回格式化的报告字符串。
     * 必须在 AdjusterSolveEvaluate 调用之后、Problem 析构前调用（cost 指针仍有效）。
    */
    std::string SolveEvaluateReport(const std::vector<Point>& points,
                       const std::vector<ObservationPtr>& observations);

    // 平差报告
    ceres::Solver::Summary summary_;
    std::string reliability_report_;

    // 可靠性指标（由 SolveEvaluateReport 在 Solve 内部填充）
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