#include "utility.h"

namespace geodetic_network_adjustment {

void saveNetworkSvg(const std::string& filename,
                    const std::vector<Point>& points,
                    const std::vector<ObservationPtr>& observations) {
    if (points.empty()) {
        std::cerr << "Warning: no points to draw.\n";
        return;
    }

    // 点 ID -> 点对象 快速查找
    std::unordered_map<std::string, const Point*> ptMap;
    for (const auto& p : points) ptMap[p.id_] = &p;

    // 计算包围盒
    double xMin = std::numeric_limits<double>::max(), xMax = -xMin;
    double yMin = xMin, yMax = -xMin;
    for (const auto& p : points) {
        xMin = std::min(xMin, p.x_); xMax = std::max(xMax, p.x_);
        yMin = std::min(yMin, p.y_); yMax = std::max(yMax, p.y_);
    }

    double range = std::max(xMax - xMin, yMax - yMin) * 1.2; // 留 10% 边距
    double cx = (xMin + xMax) / 2, cy = (yMin + yMax) / 2;

    const double S = 700; // SVG 画布尺寸
    auto tx = [&](double x) { return (x - cx + range/2) / range * S; };
    auto ty = [&](double y) { return S - (y - cy + range/2) / range * S; }; // Y 轴翻转（北向上）

    std::ofstream f(filename);
    f << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
      << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << S << " " << S << "\">\n"
      << "  <rect width=\"100%\" height=\"100%\" fill=\"#fafafa\"/>\n"
      << "  <g stroke=\"#aaa\" stroke-width=\"1.2\">\n";

    // 画距离观测边
    for (const auto& obs : observations) {
        if (obs->type() != "distance") continue;
        auto* d = static_cast<DistanceObservation*>(obs.get());
        auto* p1 = ptMap[d->from_];
        auto* p2 = ptMap[d->to_];
        if (!p1 || !p2) continue;
        f << "    <line x1=\"" << tx(p1->x_) << "\" y1=\"" << ty(p1->y_)
          << "\" x2=\"" << tx(p2->x_) << "\" y2=\"" << ty(p2->y_) << "\"/>\n";
    }
    f << "  </g>\n";

    // 画点 + 标签
    for (const auto& p : points) {
        double x = tx(p.x_), y = ty(p.y_);
        const char* color = (p.type_ == Point::CONTROL) ? "#e74c3c" : "#3498db";
        f << "  <circle cx=\"" << x << "\" cy=\"" << y
          << "\" r=\"4\" fill=\"" << color << "\" stroke=\"#333\" stroke-width=\"1\"/>\n"
          << "  <text x=\"" << x + 7 << "\" y=\"" << y + 4
          << "\" font-size=\"12\" fill=\"#333\">" << p.id_ << "</text>\n";
    }

    // 图例
    f << "  <g transform=\"translate(10,10)\">\n"
      << "    <rect width=\"130\" height=\"50\" fill=\"white\" stroke=\"#ccc\" rx=\"4\"/>\n"
      << "    <circle cx=\"18\" cy=\"20\" r=\"4\" fill=\"#3498db\" stroke=\"#333\" stroke-width=\"1\"/>\n"
      << "    <text x=\"28\" y=\"24\" font-size=\"11\" fill=\"#333\">未知点</text>\n"
      << "    <circle cx=\"18\" cy=\"40\" r=\"4\" fill=\"#e74c3c\" stroke=\"#333\" stroke-width=\"1\"/>\n"
      << "    <text x=\"28\" y=\"44\" font-size=\"11\" fill=\"#333\">已知点</text>\n"
      << "  </g>\n";

    f << "</svg>\n";
    std::cout << "Network diagram saved to " << filename << "\n";
}

void computeApproximatePoints(std::vector<Point>& points,
                              const std::vector<ObservationPtr>& observations) {
    std::unordered_map<std::string, Point*> ptMap;
    for (auto& p : points) ptMap[p.id_] = &p;

    // 构建距离查找表：dists[测站][目标] = 距离(m)
    std::unordered_map<std::string, std::unordered_map<std::string, double>> dists;
    // 构建角度查找表：angles[测站] = {(from, to, 角度弧度值), ...}
    struct AngRec { std::string from, to; double value; };
    std::unordered_map<std::string, std::vector<AngRec>> angles;

    for (const auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            dists[d->from_][d->to_] = d->value_;
            dists[d->to_][d->from_] = d->value_; // 双向存储
        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            angles[a->station_].push_back({a->from_, a->to_, a->value_});
        }
    }

    // 已知控制点标记为已解算
    std::unordered_set<std::string> solved;
    for (const auto& p : points)
        if (p.type_ == Point::CONTROL)
            solved.insert(p.id_);

    // 迭代极坐标交会：从已知测站出发，用角度推算方位角，用距离推算坐标
    bool progress;
    do {
        progress = false;
        for (auto& p : points) {
            if (p.type_ != Point::UNKNOWN || solved.count(p.id_)) continue;

            bool found = false;
            for (const auto& [station, angList] : angles) {
                if (!solved.count(station)) continue;
                if (found) break;

                for (const auto& ang : angList) {
                    if (ang.to == p.id_ && solved.count(ang.from)) {
                        // 前交会：已知测站→from方位角，角度给出测站→to(=p)方位角
                        auto* pSta = ptMap[station];
                        auto* pFrom = ptMap[ang.from];
                        double azFrom = std::atan2(pFrom->y_ - pSta->y_,
                                                   pFrom->x_ - pSta->x_);
                        double azTo = azFrom + ang.value; // 无需归一化，cos/sin周期2π
                        auto it = dists.find(station);
                        if (it != dists.end() && it->second.count(p.id_)) {
                            double d = it->second.at(p.id_);
                            p.x_ = pSta->x_ + d * std::cos(azTo);
                            p.y_ = pSta->y_ + d * std::sin(azTo);
                            solved.insert(p.id_);
                            progress = true;
                            found = true;
                            break;
                        }
                    } else if (ang.from == p.id_ && solved.count(ang.to)) {
                        // 后交会：已知测站→to方位角，角度反推算测站→from(=p)方位角
                        auto* pSta = ptMap[station];
                        auto* pTo = ptMap[ang.to];
                        double azTo = std::atan2(pTo->y_ - pSta->y_,
                                                 pTo->x_ - pSta->x_);
                        double azFrom = azTo - ang.value;
                        auto it = dists.find(station);
                        if (it != dists.end() && it->second.count(p.id_)) {
                            double d = it->second.at(p.id_);
                            p.x_ = pSta->x_ + d * std::cos(azFrom);
                            p.y_ = pSta->y_ + d * std::sin(azFrom);
                            solved.insert(p.id_);
                            progress = true;
                            found = true;
                            break;
                        }
                    }
                }
            }
        }
    } while (progress);
}

std::string computeReliability(const std::vector<Point>& points,
                                const std::vector<ObservationPtr>& observations) {
    // 点 ID -> 点坐标快速查找
    std::unordered_map<std::string, const Point*> ptMap;
    for (const auto& p : points) ptMap[p.id_] = &p;

    // 未知点 → 列索引映射（每个未知点占 2 列：x, y）
    std::unordered_map<std::string, int> colIdx;
    int nCols = 0;
    for (const auto& p : points)
        if (p.type_ == Point::UNKNOWN) {
            colIdx[p.id_] = nCols;
            nCols += 2; // 每个未知点占 2 列：x, y
        }

    if (nCols == 0) return "";
    int nObs = (int)observations.size();
    if (nObs == 0) return "";

    // 加权设计矩阵 J (nObs × nCols)
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(nObs, nCols);

    // 逐观测值计算雅可比行（公式版本，独立于 Ceres Evaluate）
    for (int i = 0; i < nObs; i++) {
        const auto& obs = observations[i];
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            auto* p1 = ptMap.at(d->from_);
            auto* p2 = ptMap.at(d->to_);
            double dx = p1->x_ - p2->x_, dy = p1->y_ - p2->y_;
            double D = std::sqrt(dx * dx + dy * dy);
            if (D > 1e-12) {
                double inv_std = 1.0 / d->std_error_;
                double base = 1000.0 * inv_std / D;
                if (auto it = colIdx.find(d->from_); it != colIdx.end()) {
                    J(i, it->second) = base * dx; J(i, it->second + 1) = base * dy;
                }
                if (auto it = colIdx.find(d->to_); it != colIdx.end()) {
                    J(i, it->second) = -base * dx; J(i, it->second + 1) = -base * dy;
                }
            }
        } else if (obs->type() == "angle") {
            auto* a = static_cast<AngleObservation*>(obs.get());
            auto* pS = ptMap.at(a->station_);
            auto* pF = ptMap.at(a->from_);
            auto* pT = ptMap.at(a->to_);
            double dxF = pF->x_ - pS->x_, dyF = pF->y_ - pS->y_;
            double dxT = pT->x_ - pS->x_, dyT = pT->y_ - pS->y_;
            double Df2 = dxF*dxF + dyF*dyF, Dt2 = dxT*dxT + dyT*dyT;
            double iDf2 = (Df2 < 1e-12) ? 0 : 1/Df2, iDt2 = (Dt2 < 1e-12) ? 0 : 1/Dt2;
            double k = 206265.0 / a->std_error_;
            if (auto it = colIdx.find(a->station_); it != colIdx.end()) {
                J(i, it->second) = k * (dyT*iDt2 - dyF*iDf2);
                J(i, it->second+1) = k * (dxF*iDf2 - dxT*iDt2);
            }
            if (auto it = colIdx.find(a->from_); it != colIdx.end()) {
                J(i, it->second) = k * dyF*iDf2; J(i, it->second+1) = k * (-dxF*iDf2);
            }
            if (auto it = colIdx.find(a->to_); it != colIdx.end()) {
                J(i, it->second) = k * (-dyT*iDt2); J(i, it->second+1) = k * dxT*iDt2;
            }
        }
    }

    Eigen::MatrixXd N = J.transpose() * J;
    Eigen::LLT<Eigen::MatrixXd> llt(N);
    if (llt.info() != Eigen::Success) return "";

    std::ostringstream oss;
    oss << "\n=== Reliability Analysis ===\n\n";

    double sum_r = 0, min_r = 2.0;
    for (int i = 0; i < nObs; i++) {
        Eigen::VectorXd x = llt.solve(J.row(i).transpose());
        double ri = 1.0 - J.row(i).dot(x);
        sum_r += ri;
        if (ri < min_r) min_r = ri;

        const auto& obs = observations[i];
        std::string label;
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            label = d->from_ + " - " + d->to_;
        } else {
            auto* a = static_cast<AngleObservation*>(obs.get());
            label = a->from_ + " - " + a->station_ + " - " + a->to_;
        }
        oss << obs->type() << "  " << label << "  " << std::setprecision(6) << ri << "\n";
    }

    oss << "\n--- Summary ---\n"
        << std::fixed << std::setprecision(6)
        << "Mean redundancy:   " << (sum_r / nObs) << "\n"
        << "Min redundancy:    " << min_r << "\n";

    return oss.str();
}

} // namespace geodetic_network_adjustment
