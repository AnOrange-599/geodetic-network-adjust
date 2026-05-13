#include "adjuster.h"

namespace geodetic_network_adjustment {

bool Adjuster::solve(std::vector<Point>& points, std::vector<ObservationPtr>& observations) {
    ceres::Problem problem;

    // 每个点分配一个 [x, y] 参数块
    std::unordered_map<std::string, double*> paramBlocks;
    std::vector<std::array<double, 2>> params(points.size());
    for (size_t i = 0; i < points.size(); i++) {
        params[i] = {points[i].x_, points[i].y_};
        paramBlocks[points[i].id_] = params[i].data();
        problem.AddParameterBlock(params[i].data(), 2);
        if (points[i].type_ == Point::CONTROL)
            problem.SetParameterBlockConstant(params[i].data());
    }

    // 添加残差块
    for (auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            auto it1 = paramBlocks.find(d->from_);
            auto it2 = paramBlocks.find(d->to_);
            if (it1 == paramBlocks.end() || it2 == paramBlocks.end()) continue;

            double weight = 1.0 / d->std_error_;
            auto* cost = new ceres::AutoDiffCostFunction<DistanceResidual, 1, 2, 2>(
                new DistanceResidual(d->value_, weight));
            problem.AddResidualBlock(cost, nullptr, it1->second, it2->second);

        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            auto itS = paramBlocks.find(a->station_);
            auto itF = paramBlocks.find(a->from_);
            auto itT = paramBlocks.find(a->to_);
            if (itS == paramBlocks.end() || itF == paramBlocks.end() || itT == paramBlocks.end()) continue;

            double weight = 1.0 / a->std_error_;
            auto* cost = new ceres::AutoDiffCostFunction<AngleResidual, 1, 2, 2, 2>(
                new AngleResidual(a->value_, weight));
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
