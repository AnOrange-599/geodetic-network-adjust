#include "simulator.h"
#include <random>
#include <cmath>

namespace geodetic_network_adjustment {
/*
查找ID对应的点的指针，如果不存在则返回nullptr
*/
static Point* findPoint(const std::string& id, std::vector<Point>* points) {
    for (auto& p : *points)
        if (p.id_ == id) return &p;
    return nullptr;
}

void Simulator::simulate(ObservationPtr& observation) {
    if (observation->type() == "distance") {
        simulateDistance(dynamic_cast<DistanceObservation&>(*observation));
    } else if (observation->type() == "angle") {
        simulateAngle(dynamic_cast<AngleObservation&>(*observation));
    } else {
        std::cerr << "Unknown observation type: " << observation->type() << std::endl;
    }
}

void Simulator::simulateDistance(DistanceObservation& observation) {
    static std::mt19937 gen(std::random_device{}());

    auto* p1 = findPoint(observation.from_, points_);
    auto* p2 = findPoint(observation.to_, points_);
    if (!p1 || !p2) return;

    double dx = p1->x_ - p2->x_;
    double dy = p1->y_ - p2->y_;
    observation.value_ = std::sqrt(dx * dx + dy * dy);

    double std_error = distance_fixed_error_mm_ + distance_scale_error_ppm_ * observation.value_ * 1e-4; // 理论中误差，单位为mm
    std_error = std_error/sqrt(observation.rounds_); // 考虑测回数！

    // 生成符合正态分布的误差
    double error;
    do {
        error = std::normal_distribution<double>{0.0, std_error}(gen);
    } while (std::abs(error) > 3 * std_error);
    observation.value_ += error*1e-3; // 加入误差，注意转换单位
    observation.std_error_ = std_error; // 更新标准差，后续用于定权，单位是mm
}

void Simulator::simulateAngle(AngleObservation& observation) {
    static std::mt19937 gen(std::random_device{}());

    auto* station = findPoint(observation.station_, points_);
    auto* from_pt = findPoint(observation.from_, points_);
    auto* to_pt   = findPoint(observation.to_, points_);
    if (!station || !from_pt || !to_pt) return;

    double bearing_from = std::atan2(from_pt->y_ - station->y_, from_pt->x_ - station->x_); // 起点到站点的方位角
    double bearing_to   = std::atan2(to_pt->y_ - station->y_,   to_pt->x_ - station->x_); // 终点到站点的方位角

    double angle = bearing_to - bearing_from; // 观度观测值（弧度制）。注意！如果逆时针旋转，角度为正；如果顺时针旋转，角度为负
    if (angle < 0) angle += 2 * M_PI; // 确保角度在0到2π之间

    observation.value_ = angle;

    double std_error_sec = angle_error_sec_ / sqrt(observation.rounds_); // 考虑测回数，单位为秒
    double std_error_rad = std_error_sec / 206265;

    double error;
    do {
        error = std::normal_distribution<double>{0.0, std_error_rad}(gen);
    } while (std::abs(error) > 3 * std_error_rad);
    observation.value_ += error;
    observation.std_error_ = std_error_sec; // 单位为秒
}

} // namespace geodetic_network_adjustment
