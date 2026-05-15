#include "adjuster.h"

namespace geodetic_network_adjustment {

bool Adjuster::AdjusterSolve(std::vector<Point>& points, std::vector<ObservationPtr>& observations) {
    ceres::Problem problem;

    // 每个点分配一个 [x, y] 参数块，这是待优化参数
    std::unordered_map<std::string, double*> paramBlocks; // 实际上是为了方便根据点ID快速找到对应的[x,y]坐标
    std::vector<std::array<double, 2>> params(points.size()); // 每个点的 [x, y] 坐标
    for (size_t i = 0; i < points.size(); i++) {
        params[i] = {points[i].x_, points[i].y_}; // 初始化参数为当前点的坐标值
        paramBlocks[points[i].id_] = params[i].data();
        problem.AddParameterBlock(params[i].data(), 2);
        if (points[i].type_ == Point::CONTROL) // 控制点坐标固定，不允许优化
            problem.SetParameterBlockConstant(params[i].data());
    }

    // 添加残差块
    for (auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get()); // 从基类转换为距离观测指针
            auto it1 = paramBlocks.find(d->from_); // 根据从观测值中提取的起点ID，得到起点的[x,y]数组的指针
            auto it2 = paramBlocks.find(d->to_); // 得到终点的[x,y]数组的指针
            if (it1 == paramBlocks.end() || it2 == paramBlocks.end()) continue; // 如果点不存在，跳过

            auto* cost = new ceres::AutoDiffCostFunction<DistanceResidual, 1, 2, 2>( // 输入参数，分别是代价函数名、残差维度、参数块1维度、参数块2维度
                new DistanceResidual(d->value_, d->std_error_)); // 创建距离残差函数，输入参数为距离和标准误差，输出参数为残差
            problem.AddResidualBlock(cost, nullptr, it1->second, it2->second); // 添加距离残差函数到问题中，注意参数顺序为：残差函数指针，未使用，起点坐标指针，终点坐标指针

        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            auto itS = paramBlocks.find(a->station_); // 站点坐标
            auto itF = paramBlocks.find(a->from_); // 起点坐标
            auto itT = paramBlocks.find(a->to_); // 终点坐标
            if (itS == paramBlocks.end() || itF == paramBlocks.end() || itT == paramBlocks.end()) continue;

            auto* cost = new ceres::AutoDiffCostFunction<AngleResidual, 1, 2, 2, 2>( // 残差块是1维的，参数块1是站点坐标，参数块2是起点坐标，参数块3是终点坐标，都是2维的
                new AngleResidual(a->value_, a->std_error_));
            problem.AddResidualBlock(cost, nullptr, itS->second, itF->second, itT->second);
        }
    }

    // 求解
    ceres::Solver::Options options;
    options.minimizer_progress_to_stdout = true;
    ceres::Solve(options, &problem, &summary_);

    // 写回未知点坐标
    for (size_t i = 0; i < points.size(); i++) {
        if (points[i].type_ == Point::UNKNOWN) {
            points[i].x_ = params[i][0];
            points[i].y_ = params[i][1];
        }
    }

    return summary_.IsSolutionUsable();
}

} // namespace geodetic_network_adjustment
