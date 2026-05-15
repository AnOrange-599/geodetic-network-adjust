#pragma once

#include <string>
#include <vector>
#include "point.h"
#include "observation.h"
#include "simulator.h"



namespace geodetic_network_adjustment {

/*
将控制网绘制为 SVG 示意图并保存到文件。
输入参数：
- filename：输出文件名，包含路径。
- points：包含所有点的向量。
- observations：包含所有观测值的向量。
根据points绘制点的位置，根据observations中的距离观测值绘制边。
(这个函数完全是AI写的😊😊)
*/ 
void saveNetworkSvg(const std::string& filename,
                    const std::vector<Point>& points,
                    const std::vector<ObservationPtr>& observations);

/*
用距离交会从已知点出发推算未知点的近似坐标，用于平差初始值。
仅修改 points 中 UNKNOWN 类型点的 x_, y_。
(这个函数完全是AI写的😊😊)
*/ 
void computeApproximatePoints(std::vector<Point>& points,
                              const std::vector<ObservationPtr>& observations);

/*
平差后评估：计算验后单位权中误差、观测值冗余数、内部可靠性 MDB。
输出到 outDir/reliability.txt。
*/
std::string computeReliability(const std::vector<Point>& points,
                                const std::vector<ObservationPtr>& observations);






} // namespace geodetic_network_adjustment
