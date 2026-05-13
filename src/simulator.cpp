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
    observation.std_error_ = std_error*1e-3; // 更新标准差，后续用于定权，单位是米
}

void Simulator::simulateAngle(AngleObservation& observation) {
    static std::mt19937 gen(std::random_device{}());

    auto* station = findPoint(observation.station_, points_);
    auto* from_pt = findPoint(observation.from_, points_);
    auto* to_pt   = findPoint(observation.to_, points_);
    if (!station || !from_pt || !to_pt) return;

    double bearing_from = std::atan2(from_pt->y_ - station->y_, from_pt->x_ - station->x_);
    double bearing_to   = std::atan2(to_pt->y_ - station->y_,   to_pt->x_ - station->x_);

    double angle = bearing_to - bearing_from;
    if (angle < 0) angle += 2 * M_PI;

    observation.value_ = angle;

    double std_error = angle_error_sec_ / 206265;
    std_error = std_error/sqrt(observation.rounds_); // 考虑测回数！

    double error;
    do {
        error = std::normal_distribution<double>{0.0, std_error}(gen);
    } while (std::abs(error) > 3 * std_error);
    observation.value_ += error;
    observation.std_error_ = std_error; // 更新标准差，后续用于定权
}

} // namespace geodetic_network_adjustment
