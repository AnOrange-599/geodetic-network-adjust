#include "adjuster.h"

namespace geodetic_network_adjustment {

bool Adjuster::AdjusterSolveAutoDiff(std::vector<Point>& points, std::vector<ObservationPtr>& observations) {
    ceres::Problem problem;

    // 每个点分配一个 [x, y] 参数块，这是待优化参数
    std::unordered_map<std::string, double*> paramBlocks; // 实际上是为了方便根据点ID快速找到对应的[x,y]坐标，array是一种固定大小的数组
    std::vector<std::array<double, 2>> params(points.size()); // 每个点的 [x, y] 坐标
    // 将每个点的xy坐标作为优化参数，放入参数块中
    for (size_t i = 0; i < points.size(); i++) {
        params[i] = {points[i].x_, points[i].y_}; // 初始化参数为当前点的坐标值，这个是深拷贝/值拷贝！保证参数块中的坐标值不会被修改🧐
        paramBlocks[points[i].id_] = params[i].data(); // 这个是指针拷贝！保证同一块参数内存地址的统一！🚨
        problem.AddParameterBlock(params[i].data(), 2); // 添加参数块到问题中，参数块维度为2，即[x,y]
        if (points[i].type_ == Point::CONTROL) // 控制点坐标固定，不允许优化
            problem.SetParameterBlockConstant(params[i].data());
    }

    // 添加残差块
    for (auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get()); // 从基类转换为距离观测指针
            auto it1 = paramBlocks.find(d->from_); // 根据从观测值中提取的起点ID，得到起点的字典迭代器（需要提取second才能得到数组指针！）
            auto it2 = paramBlocks.find(d->to_); // 得到终点的字典迭代器
            if (it1 == paramBlocks.end() || it2 == paramBlocks.end()) continue; // 如果点不存在，跳过
            // 创建距离残差函数
            auto* cost = new ceres::AutoDiffCostFunction<DistanceResidual, 1, 2, 2>( // 输入参数，分别是代价函数名、残差维度、参数块1维度、参数块2维度
                new DistanceResidual(d->value_, d->std_error_)); // 创建距离残差函数，输入参数为距离和标准误差，输出参数为残差。因为观测值和理论标准差是不随优化改变的，可以直接传入。
            problem.AddResidualBlock(cost, nullptr, it1->second, it2->second); // 添加距离残差函数到问题中，注意参数顺序为：残差函数指针，未使用（鲁棒核函数），起点坐标指针，终点坐标指针。这里的second其实是字典的值（数组的指针，指向[x,y]坐标数组）

        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            auto itS = paramBlocks.find(a->station_); // 站点坐标
            auto itF = paramBlocks.find(a->from_); // 起点坐标
            auto itT = paramBlocks.find(a->to_); // 终点坐标
            if (itS == paramBlocks.end() || itF == paramBlocks.end() || itT == paramBlocks.end()) continue;

            auto* cost = new ceres::AutoDiffCostFunction<AngleResidual, 1, 2, 2, 2>( // 残差块是1维的，参数块1是站点坐标，参数块2是起点坐标，参数块3是终点坐标，都是2维的
                new AngleResidual(a->value_, a->std_error_));
            problem.AddResidualBlock(cost, nullptr, itS->second, itF->second, itT->second); // 将具体参数传递到问题中，残差是对参数的函数
        }
    }

    // 求解
    ceres::Solver::Options options;
    options.minimizer_progress_to_stdout = false; // 打印求解进度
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

bool Adjuster::AdjusterSolveEvaluate(std::vector<Point>& points,
                                      std::vector<ObservationPtr>& observations) {
    costRecords_.clear();
    ceres::Problem problem;

    // 参数块设置（与 AutoDiff 版本完全相同）
    std::unordered_map<std::string, double*> paramBlocks;
    std::vector<std::array<double, 2>> params(points.size());
    for (size_t i = 0; i < points.size(); i++) {
        params[i] = {points[i].x_, points[i].y_};
        paramBlocks[points[i].id_] = params[i].data();
        problem.AddParameterBlock(params[i].data(), 2);
        if (points[i].type_ == Point::CONTROL)
            problem.SetParameterBlockConstant(params[i].data());
    }

    // 添加残差块——使用手动求导的 CostFunction，同时记录 CostFunction 供后续可靠性用
    for (auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            auto it1 = paramBlocks.find(d->from_);
            auto it2 = paramBlocks.find(d->to_);
            if (it1 == paramBlocks.end() || it2 == paramBlocks.end()) continue;

            auto* cost = new DistanceCostFunction(d->value_, d->std_error_); // 创建距离残差函数，注意与自动求导的区别
            problem.AddResidualBlock(cost, nullptr, it1->second, it2->second);

            costRecords_.push_back({cost, {d->from_, d->to_}});

        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            auto itS = paramBlocks.find(a->station_);
            auto itF = paramBlocks.find(a->from_);
            auto itT = paramBlocks.find(a->to_);
            if (itS == paramBlocks.end() || itF == paramBlocks.end() || itT == paramBlocks.end()) continue;

            auto* cost = new AngleCostFunction(a->value_, a->std_error_);
            problem.AddResidualBlock(cost, nullptr, itS->second, itF->second, itT->second);

            costRecords_.push_back({cost, {a->station_, a->from_, a->to_}}); // 记录角度残差函数，输入参数为角度和标准误差，输出参数为残差。
        }
    }

    ceres::Solver::Options options;
    options.minimizer_progress_to_stdout = false;
    ceres::Solve(options, &problem, &summary_);

    for (size_t i = 0; i < points.size(); i++) {
        if (points[i].type_ == Point::UNKNOWN) {
            points[i].x_ = params[i][0];
            points[i].y_ = params[i][1];
        }
    }

    // Problem 仍在作用域内，cost func 有效，生成可靠性报告和费用信息
    reliability_report_ = report(points, observations);

    return summary_.IsSolutionUsable();
}

std::string Adjuster::report(const std::vector<Point>& points,
                                          const std::vector<ObservationPtr>& observations) {
    if (costRecords_.empty()) return "";

    std::unordered_map<std::string, const Point*> ptMap;
    for (const auto& p : points) ptMap[p.id_] = &p;

    std::unordered_map<std::string, int> colIdx;
    int nCols = 0;
    for (const auto& p : points)
        if (p.type_ == Point::UNKNOWN) {
            colIdx[p.id_] = nCols;
            nCols += 2;
        }
    if (nCols == 0) return "";

    int nObs = (int)costRecords_.size();
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(nObs, nCols);

    for (int i = 0; i < nObs; i++) {
        const auto& rec = costRecords_[i];
        int nb = (int)rec.pt_ids.size();

        std::vector<double> param_data(nb * 2);
        std::vector<const double*> params(nb);
        for (int b = 0; b < nb; b++) {
            auto* pt = ptMap.at(rec.pt_ids[b]);
            param_data[b * 2]     = pt->x_;
            param_data[b * 2 + 1] = pt->y_;
            params[b] = &param_data[b * 2];
        }

        std::vector<double> jac_data(nb * 2);
        std::vector<double*> jac_ptrs(nb);
        for (int b = 0; b < nb; b++)
            jac_ptrs[b] = &jac_data[b * 2];

        double residual[1];
        rec.cost->Evaluate((const double* const*)(params.data()),
                           residual, jac_ptrs.data());

        for (int b = 0; b < nb; b++) {
            if (auto it = colIdx.find(rec.pt_ids[b]); it != colIdx.end()) {
                J(i, it->second)     = jac_data[b * 2];
                J(i, it->second + 1) = jac_data[b * 2 + 1];
            }
        }
    }

    Eigen::MatrixXd N = J.transpose() * J;
    Eigen::LLT<Eigen::MatrixXd> llt(N);
    if (llt.info() != Eigen::Success) return "";

    std::ostringstream oss;
    oss << "\n=== Reliability Analysis ===\n\n";

    mean_redundancy_ = 0; min_redundancy_ = 2.0;
    for (int i = 0; i < nObs; i++) {
        const auto& rec = costRecords_[i];
        Eigen::VectorXd x = llt.solve(J.row(i).transpose());
        double ri = 1.0 - J.row(i).dot(x);
        mean_redundancy_ += ri;
        if (ri < min_redundancy_) min_redundancy_ = ri;

        std::string label = rec.pt_ids[0];
        for (size_t k = 1; k < rec.pt_ids.size(); k++)
            label += " - " + rec.pt_ids[k];

        oss << (rec.pt_ids.size() == 2 ? "distance" : "angle") << "  "
            << label << "  " << std::setprecision(6) << ri << "\n";
    }

    mean_redundancy_ /= nObs; // 平均可靠性
    int dof = nObs - nCols; // 多余观测个数
    posterior_sigma_mm_ = (dof > 0) ? std::sqrt(2.0 * summary_.final_cost / dof) : 0.0; // 验后单位权中误差 (mm)，也就是sqrt(残差平方和/多余观测个数)

    // 费用估算（市场常规价格）
    {
        std::unordered_set<std::string> stations;
        double cost = 0;
        for (const auto& obs : observations) {
            if (obs->type() == "distance") {
                auto* d = static_cast<DistanceObservation*>(obs.get());
                cost += 50.0 + d->value_ * 0.1;       // 50元保底 + 0.1元/m
            } else if (obs->type() == "angle") {
                auto* a = static_cast<AngleObservation*>(obs.get());
                stations.insert(a->station_);
                cost += 80.0;                           // 80元/方向
            }
        }
        cost += stations.size() * 500.0;                // 500元/站设站费
        total_cost_ = cost;
    }

    oss << "\n--- Summary ---\n"
        << std::fixed << std::setprecision(6)
        << "Mean redundancy:          " << mean_redundancy_ << "\n"
        << "Min redundancy:           " << min_redundancy_ << "\n"
        << "Posterior σ₀ (mm):        " << posterior_sigma_mm_ << "\n"
        << std::fixed << std::setprecision(0)
        << "Total survey cost💴: " << total_cost_ << " RMB\n";

    return oss.str();
}

} // namespace geodetic_network_adjustment