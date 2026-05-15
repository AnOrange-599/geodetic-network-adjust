#include "utility.h"

#include <fstream>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <limits>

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

} // namespace geodetic_network_adjustment
