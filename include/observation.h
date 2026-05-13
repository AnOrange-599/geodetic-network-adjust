#pragma once

#include <string>
#include <memory>
#include <vector>

namespace geodetic_network_adjustment {

/// 观测值基类
class Observation {
public:
    Observation() = default;
    Observation(double value, double stddev, int rounds = 1) : value_(value), std_error_(stddev), rounds_(rounds) {}

    virtual ~Observation() = default;
    virtual std::string type() const = 0;

    double value_ = 0.0; // 距离观测值或角度观测值（弧度制）
    double std_error_ = 1.0; // 标准差，在模拟法中，根据测回数和仪器标称精度确定。后续用于定权，单位是米/弧度，为了与观测值保持一致
    int rounds_ = 1; // 测回数，默认1次
};

// 单个距离观测值
class DistanceObservation : public Observation {
public:
    // 可以在没有具体观测值的情况下完成构造，只需要知道两个点的ID即可，观测值可以后续填充
    DistanceObservation(const std::string& from, const std::string& to, int rounds = 1, double distance = 0.0, double stddev = 1.0)
        : Observation(distance, stddev, rounds), from_(from), to_(to) {}

    std::string type() const override { return "distance"; }
    std::string from_;
    std::string to_;
};

// 单个角度观测值
class AngleObservation : public Observation {
public:
    // 可以在没有具体观测值的情况下完成构造，只需要知道站号、起点、终点的ID即可，观测值可以后续填充
    AngleObservation(const std::string& station, const std::string& from,
                     const std::string& to, int rounds = 1, double angleDeg = 0.0, double stddevSec = 1.0)
        : Observation(angleDeg, stddevSec, rounds), station_(station), from_(from), to_(to) {}
    
    std::string type() const override { return "angle"; }
    std::string station_;
    std::string from_;
    std::string to_;
};

// 要实现运行时的多态，一定要使用智能指针！而不能直接使用实例化的对象！⭐⭐⭐
using ObservationPtr = std::unique_ptr<Observation>;

} // namespace geodetic_network_adjustment

