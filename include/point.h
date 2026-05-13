#pragma once
#include "common_include.h"

namespace geodetic_network_adjustment {

class Point {
public:
    enum Type { CONTROL, UNKNOWN }; 

    // 默认构造函数
    Point() = default;

    // 带参数的构造函数，支持二维和三维初始化
    Point(const std::string& id, Type type, double x, double y, double z = 0.0)
        : id_(id), type_(type), x_(x), y_(y), z_(z) {}

    // 暂时使用公有数据成员，保持代码逻辑简单
    std::string id_;
    Type type_ = UNKNOWN;
    double x_ = 0.0;
    double y_ = 0.0;
    double z_ = 0.0; // 其实在平面边角网大概不需要Z方向坐标
};

} // namespace geodetic_network_adjustment