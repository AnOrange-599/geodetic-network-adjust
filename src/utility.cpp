#include "utility.h"

#include <fstream>
#include <unordered_map>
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

} // namespace geodetic_network_adjustment
