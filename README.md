# GeodeticNetworkAdjustment — 边角网平差与质量评估

基于 Ceres Solver 的边角网间接平差程序，支持模拟观测值、两种平差模式、可靠性分析、精度评定和费用估算。

## 功能

- **边角网平差**：支持距离观测值和方向观测值，控制点固定、未知点优化
- **两种解算模式**：
  - `evaluate` — 手动求导（SizedCostFunction），通过 `Evaluate()` 提取雅可比矩阵，计算可靠性
  - `autodiff` — Ceres 自动求导，使用公式版可靠性评估
- **近似坐标推算**：极坐标交会法从控制点出发自动推算未知点初始坐标
- **观测值模拟**：根据标称精度为观测值添加随机噪声
- **可靠性分析**：逐观测值冗余数 rᵢ、平均/最小冗余数
- **精度评定**：验后单位权中误差 σ₀（mm）
- **费用估算**：按市场常规价格估算测量总费用
- **可视化**：输出控制网 SVG 示意图
- **配置文件驱动**：通过 YAML 配置选择模式、输出路径、网型参数

## 依赖

- Eigen 3.4：[https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz](https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz)

- Yaml-cpp 0.6.3：[https://codeload.github.com/jbeder/yaml-cpp/tar.gz/refs/tags/yaml-cpp-0.6.3](https://codeload.github.com/jbeder/yaml-cpp/tar.gz/refs/tags/yaml-cpp-0.6.3)

- Glog 0.6.0：[https://codeload.github.com/google/glog/tar.gz/refs/tags/v0.6.0](https://codeload.github.com/google/glog/tar.gz/refs/tags/v0.6.0)

- Ceres-Solver 2.1.0：[https://ceres-solver.googlesource.com/ceres-solver/+archive/f68321e7de8929fbcdb95dd42877531e64f72f66.tar.gz](https://ceres-solver.googlesource.com/ceres-solver/+archive/f68321e7de8929fbcdb95dd42877531e64f72f66.tar.gz)


## 编译

```bash
mkdir build && cd build
cmake ..
make
```

## 使用

```bash
./GeodeticNetworkAdjustment              # 使用默认配置文件 config/network.yaml
./GeodeticNetworkAdjustment config/network_real_world.yaml  # 指定配置文件
```

程序按以下流程运行：
1. 从 YAML 读取控制网配置（点坐标、观测方案、仪器精度）
2. 绘制控制网 SVG 图
3. 根据理论值添加随机噪声，模拟实测观测值
4. 极坐标交会推算未知点近似坐标
5. 执行平差计算
6. 输出报告和关键指标

## 配置文件格式

参见 `config/network.yaml`：

```yaml
solver:
  mode: evaluate    # evaluate | autodiff

output:
  path: result      # 输出目录

points:
  - id: A
    coordinates: {x: 100.0, y: 200.0}
    type: control   # control | unknown
  - id: P1
    coordinates: {x: 240.0, y: 400.0}
    type: unknown

observations:
  - station: A
    rounds: 2
    targets: [B, P1, P2, P3]   # 自动生成距离和角度观测值

instrument:
  distance_fixed_error_mm: 5    # 测距固定误差 (mm)
  distance_scale_error_ppm: 1   # 测距比例误差 (ppm)
  angle_error_sec: 2.0          # 测角中误差 (")
```

观测值自动生成规则：
- 每个测站 → 每个目标生成一个距离观测值
- 每个测站相邻目标之间生成一个角度观测值
- 测回数 `rounds` 用于确定观测值权阵

> **注意：尽量使用英文，yaml-cpp对中文支持不完善，可能会导致解析错误。**

## 输出

报告文件 `result/report.txt` 包含：
- 平差迭代信息（初始/最终代价、迭代次数）
- 平差后坐标
- 逐观测值可靠性（类型、标签、冗余数 rᵢ）
- 平均/最小冗余数
- 验后单位权中误差 σ₀（mm）
- 测量总费用（RMB）

控制台输出关键指标摘要。

## 项目结构

```
├── config/              # YAML 配置文件
│   ├── network.yaml     # 示例控制网
│   └── network_real_world.yaml  # 真实坐标控制网
├── include/             # 头文件
│   ├── adjuster.h       # 平差器（两种模式、CostFunction、可靠性报告）
│   ├── common_include.h # 公共包含
│   ├── observation.h    # 观测值类（距离/角度）
│   ├── point.h          # 点类
│   ├── simulator.h      # 模拟器
│   └── utility.h        # 工具函数（SVG绘制、近似坐标、公式版可靠性）
├── src/                 # 实现
│   ├── main.cpp         # 主程序
│   ├── adjuster.cpp     # 平差器实现
│   ├── observation.cpp
│   ├── point.cpp
│   ├── simulator.cpp
│   └── utility.cpp
└── CMakeLists.txt
```
