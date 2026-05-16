#include "adjuster.h"

namespace geodetic_network_adjustment {

// DistanceCostFunction::Evaluate 实现
bool DistanceCostFunction::Evaluate(double const* const* parameters,
                                     double* residuals,
                                     double** jacobians) const {
    const double* p1 = parameters[0]; // 起点坐标参数块（double*），第1个元素是x，第2个元素是y
    const double* p2 = parameters[1]; // 终点坐标参数块

    double dx = p1[0] - p2[0];
    double dy = p1[1] - p2[1];
    double D = std::sqrt(dx * dx + dy * dy); // 计算距离，单位：m

    double predicted_mm = D * 1000.0; // 转换单位为mm
    residuals[0] = (predicted_mm - observed_mm_) * inv_std_error_; // 计算距离残差（加权！），权重与标准差成反比

    if (jacobians != nullptr) {
        if (D < 1e-12) { // 如果距离非常小，直接填充0，避免除0错误🚨
            if (jacobians[0] != nullptr) { jacobians[0][0] = 0.0; jacobians[0][1] = 0.0; }
            if (jacobians[1] != nullptr) { jacobians[1][0] = 0.0; jacobians[1][1] = 0.0; }
        } else {
            double J_base = 1000.0 * inv_std_error_ / D;
            // 因为Ceres对固定参数的雅可比矩阵处理方式不是填充0，而是空指针，所以这里一定要判断是否为空
            if (jacobians[0] != nullptr) {
                jacobians[0][0] = J_base * dx; // 参数块1的第1个元素，也就是残差函数对x1的偏导数，y直接消去，剩下方向向量
                jacobians[0][1] = J_base * dy;
            }
            if (jacobians[1] != nullptr) {
                jacobians[1][0] = -J_base * dx;
                jacobians[1][1] = -J_base * dy;
            }
        }
    }
    return true;
}

// AngleCostFunction::Evaluate 实现
bool AngleCostFunction::Evaluate(double const* const* parameters,
                                  double* residuals,
                                  double** jacobians) const {
    const double* S = parameters[0];
    const double* F = parameters[1];
    const double* T = parameters[2];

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

        if (jacobians[0] != nullptr) {
            jacobians[0][0] = k * (dy_to * inv_D_to2 - dy_from * inv_D_from2);
            jacobians[0][1] = k * (dx_from * inv_D_from2 - dx_to * inv_D_to2);
        }
        if (jacobians[1] != nullptr) {
            jacobians[1][0] = k * (dy_from * inv_D_from2);
            jacobians[1][1] = k * (-dx_from * inv_D_from2);
        }
        if (jacobians[2] != nullptr) {
            jacobians[2][0] = k * (-dy_to * inv_D_to2);
            jacobians[2][1] = k * (dx_to * inv_D_to2);
        }
    }
    return true;
}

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
            auto it1 = paramBlocks.find(d->from_); // 起点坐标的字典对象
            auto it2 = paramBlocks.find(d->to_); // 终点坐标的字典对象
            if (it1 == paramBlocks.end() || it2 == paramBlocks.end()) continue;

            auto* cost = new DistanceCostFunction(d->value_, d->std_error_); // 创建距离残差函数，注意与自动求导的区别
            problem.AddResidualBlock(cost, nullptr, it1->second, it2->second); // 注意参数块传入的顺序，与Evaluate的函数声明保持一致！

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
    reliability_report_ = SolveEvaluateReport(points, observations);

    return summary_.IsSolutionUsable();
}

std::string Adjuster::SolveEvaluateReport(const std::vector<Point>& points,
                                          const std::vector<ObservationPtr>& observations) {
    if (costRecords_.empty()) return ""; // 没有记录，返回空字符串。如果之前经过AdjusterSolveEvaluate进行平差，会被填充

    std::unordered_map<std::string, const Point*> ptMap; // 点ID到点的映射
    for (const auto& p : points) ptMap[p.id_] = &p; // 填充映射

    std::unordered_map<std::string, int> colIdx; // 点ID到雅可比矩阵列索引的映射
    int nCols = 0;
    for (const auto& p : points)
        if (p.type_ == Point::UNKNOWN) { // 只对未知点分配列号（因为控制点坐标不参与优化，不在雅各比矩阵的列中）
            colIdx[p.id_] = nCols; // 第1个点对应到0，第2个点对应到2……😊😊保证每个点留2个列
            nCols += 2; // 每个未知点有2个参数，分别是x和y
        }
    if (nCols == 0) return "";

    // 获取AdjusterSolveEvaluate平差得到的costRecords，里面记录了每个残差函数，和这个观测值的点数组（边长时2个点，角度时3个点）
    // 残差函数中包括：（包括了什么并不重要，重要的时cost这个对象可以干什么）使用cost对象可以直接调用Evaluate函数，计算残差和雅可比矩阵
    int nObs = (int)costRecords_.size(); // 观测值数量
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(nObs, nCols); // 雅可比矩阵维度是：观测值个数*优化参数个数

    for (int i = 0; i < nObs; i++) { // 遍历每一个观测值，也就是填充雅可比矩阵每一行
        const auto& rec = costRecords_[i]; // 获取当前观测值的记录
        int nb = (int)rec.pt_ids.size(); // 当前观测值的点数量（边长时nb=2，角度时nb=3），pt_ids其实是点号的vector，比如边长AB是{A, B}

        // 准备Evaluate函数的输入参数，也就是点的坐标参数。至于为什么会有param_data这个看起来多此一举的设计，其实是为了适配Ceres的输入要求
        std::vector<double> param_data(nb * 2); // 每个未知点有2个参数，分别是x和y
        std::vector<const double*> params(nb); // 每个未知点的坐标参数指针，借助params给Evaluate函数传入param_data中的数据
        for (int b = 0; b < nb; b++) { // 遍历每一个点
            auto* pt = ptMap.at(rec.pt_ids[b]); // 获取当前点的指针
            param_data[b * 2]     = pt->x_; // 0，2，4
            param_data[b * 2 + 1] = pt->y_; // 1，3，5
            params[b] = &param_data[b * 2]; // 只需要指向起始地址，即指向了二维数组
        }

        // 准备好这一观测值对应的**待填充的**雅可比矩阵元素。通过Evaluate给这些元素填充值
        std::vector<double> jac_data(nb * 2); // 每个未知点有2个雅可比矩阵元素，分别是x和y
        std::vector<double*> jac_ptrs(nb); // 每个未知点的雅可比矩阵元素指针，指向起始地址。🚨🚨🚨借助jac_ptrs给jac_data赋值
        for (int b = 0; b < nb; b++)
            jac_ptrs[b] = &jac_data[b * 2]; // 逐个指向对应的地址

        double residual[1]; // 残差，只有一个元素，但还是要用数组
        // 执行Evaluate，计算当前坐标下的残差和雅可比矩阵（毕竟对坐标参数的求导，矩阵元素和坐标参数有关）
        // 一次执行，计算出一次观测的残差和局部雅可比矩阵
        rec.cost->Evaluate((const double* const*)(params.data()),
                           residual, jac_ptrs.data()); // 通过Evaluate函数计算残差和**局部雅可比矩阵**。得到jac_ptrs，同时会自动对应到一维列表jac_data
        //TODO：是否要考虑控制点情况，导致雅可比矩阵元素为0。
        /* 不用，因为下面在填充的时候，只填充未知点，过滤掉了控制点的雅可比矩阵元素
        colIdx 只给未知点分配了列号（每个点在矩阵中占据2个列） */

        // 手动填充雅可比矩阵的每一行（手动填充得到稠密矩阵），而不是按照Ceres的自动填充（因为会转换为稀疏矩阵）
        for (int b = 0; b < nb; b++) { // 遍历每一个点，填充雅可比矩阵的每一行
            if (auto it = colIdx.find(rec.pt_ids[b]); it != colIdx.end()) { // it 是指向列号的字典迭代器，it->second相当于是取出列号
                J(i, it->second)     = jac_data[b * 2]; // 一定要查找这个点，在未知点中的列索引，才能填充到雅可比矩阵的对应列
                J(i, it->second + 1) = jac_data[b * 2 + 1];
            }
        }
        /* 由于Ceres复杂的使用方法，通过Evaluate计算局部雅可比矩阵进而填充，
        并没有比直接计算雅可比矩阵每一行并填充更简洁，并且过程变得更晦涩难懂
        Ceres对内存连续性要求很高，并且Evaluate通常是由solve()自动调用，在手动调用的时候，会变得很繁琐
        其实“繁琐”也仅仅是：构造参数和雅可比矩阵元素的指针，而不是直接填充
        使用.data()的意义在于，将vector转换为C风格的指针数组（Ceres的接口是C风格的） */
    }

    Eigen::MatrixXd N = J.transpose() * J; // 法矩阵
    Eigen::LLT<Eigen::MatrixXd> llt(N); //转换为**下三角阵**📐
    if (llt.info() != Eigen::Success) return ""; // 如果转换失败，返回空字符串

    std::ostringstream oss; // 输出流
    oss << "\n=== Reliability Analysis ===\n\n";

    mean_redundancy_ = 0; min_redundancy_ = 2.0;
    for (int i = 0; i < nObs; i++) {
        const auto& rec = costRecords_[i];
        Eigen::VectorXd x = llt.solve(J.row(i).transpose());
        double ri = 1.0 - J.row(i).dot(x); // 逐个观测值计算可靠性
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