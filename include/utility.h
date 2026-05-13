#pragma once

#include <string>
#include <vector>
#include "point.h"
#include "observation.h"

namespace geodetic_network_adjustment {

/*
将控制网绘制为 SVG 示意图并保存到文件。
输入参数：
- filename：输出文件名，包含路径。
- points：包含所有点的向量。
- observations：包含所有观测值的向量。
根据points绘制点的位置，根据observations中的距离观测值绘制边。
*/ 
void saveNetworkSvg(const std::string& filename,
                    const std::vector<Point>& points,
                    const std::vector<ObservationPtr>& observations);

} // namespace geodetic_network_adjustment
