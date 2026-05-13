# GeodeticNetworkAdjustment

边角网模拟法检查质量指标，包括精度、可靠性、费用

## Dependencies

- Eigen3
- Ceres Solver
- yaml-cpp

## Build

```bash
mkdir build && cd build
cmake ..
make
```

## Usage

```bash
./GeodeticNetworkAdjustment ../config/network.yaml
```
