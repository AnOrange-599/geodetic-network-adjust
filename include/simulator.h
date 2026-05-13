#pragma once
#include "observation.h"
#include "point.h"
#include "common_include.h"

using namespace std;
namespace geodetic_network_adjustment {

// 模拟器类，用于生成包含随机噪声的观测值
class Simulator {
public:
    Simulator() = default;
    ~Simulator() = default;


    // 数据成员，仪器中误差的默认值
    double distance_fixed_error_mm_ = 5.0; // 固定误差 5mm
    double distance_scale_error_ppm_ = 1.0; // 比例误差 1ppm，即百万分之一
    double angle_error_sec_ = 2.0;  // 测角中误差 2"

    vector<Point>* points_; // 点集的指针，提供上帝视角来模拟观测值误差
    

    
    // 成员函数
    void simulate(ObservationPtr& observation);
    void simulateDistance(DistanceObservation& observation);
    /*
    模拟测角观测值，得到两条边之间的夹角
    将带有误差的弧度制角度观测值填入observation.value_中
    */
    void simulateAngle(AngleObservation& observation);


};

} // namespace geodetic_network_adjustment

