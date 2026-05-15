#include "common_include.h"

#include "simulator.h"
#include "adjuster.h"
#include "point.h"
#include "observation.h"
#include "utility.h"


using namespace std;
using namespace geodetic_network_adjustment;

int main(int argc, char* argv[]) {
    string configPath = (argc >= 2) ? argv[1] : "config/network.yaml";
    string outDir = (argc >= 3) ? argv[2] : "result";
    filesystem::create_directories(outDir);

    std::vector<Point> points;
    std::vector<ObservationPtr> observations;
    Simulator simulator;

    try {
        YAML::Node root = YAML::LoadFile(configPath);

        // 从YAML配置文件中解析点
        for (const auto& node : root["points"]) {
            std::string id = node["id"].as<std::string>();
            double x = node["coordinates"]["x"].as<double>();
            double y = node["coordinates"]["y"].as<double>();
            std::string type = node["type"].as<std::string>();
            Point::Type ptType = (type == "control") ? Point::CONTROL : Point::UNKNOWN;
            points.push_back(Point(id, ptType, x, y));
        }

        // 解析观测值，注意使用基类指针实现多态！
        for (const auto& obs : root["observations"]) {
            std::string station = obs["station"].as<std::string>();
            int rounds = obs["rounds"].as<int>();
            auto targets = obs["targets"].as<std::vector<std::string>>(); // 得到观测点列表，例如：[B, P1, P2, P3]
            // 首先根据每一个观测点，实例化距离观测值
            for (size_t i = 0; i < targets.size(); i++) {
                observations.push_back(std::make_unique<DistanceObservation>(station, targets[i], rounds));
            }
            // 实例化每一个角度观测值
            for (size_t i = 1; i < targets.size(); i++) {
                observations.push_back(std::make_unique<AngleObservation>(station, targets[i - 1], targets[i], rounds));
            }
        }


        simulator.points_ = &points; // 将点集传入模拟器，提供上帝视角来模拟观测值误差
        // 解析仪器标称精度，分别是固定误差、比例误差、测角中误差
        simulator.distance_fixed_error_mm_ = root["instrument"]["distance_fixed_error_mm"].as<double>();
        simulator.distance_scale_error_ppm_ = root["instrument"]["distance_scale_error_ppm"].as<double>();
        simulator.angle_error_sec_ = root["instrument"]["angle_error_sec"].as<double>();


        // // 加载的点和观测值的数量
        // std::cout << "Loaded " << points.size() << " points, "
        //           << observations.size() << " observations.\n";

        // cout << "observations[0]: " //A->B，这是第1个距离观测值
        //     << dynamic_cast<DistanceObservation&>(*observations[0]).from_ <<"->"
        //     << dynamic_cast<DistanceObservation&>(*observations[0]).to_ << endl;

        // cout << "observations[4]: " //B-A-P1，这是第1个角度观测值
        //     << dynamic_cast<AngleObservation&>(*observations[4]).from_ <<"-"
        //     << dynamic_cast<AngleObservation&>(*observations[4]).station_ <<"-"
        //     << dynamic_cast<AngleObservation&>(*observations[4]).to_ << endl;
        
        // //检查距离观测值个数，使用虚函数type()
        // int distanceObsCount = 0;
        // for(auto& obs : observations)
        //     if(obs->type() == "distance")
        //         distanceObsCount++;
        // cout << "distanceObsCount: " << distanceObsCount << endl;
        // cout << "angleObsCount: " << observations.size() - distanceObsCount << endl;

        cout<<"YAML file read successfully!"<<endl;

        saveNetworkSvg(outDir + "/network.svg", points, observations); // 绘制控制网的SVG图

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    // 添加噪声，模拟构建观测值（根据坐标计算理论值 + 叠加随机噪声）
    for (auto& obs : observations)
        simulator.simulate(obs);

    cout<<"Simulation done! Obtained noisy observations close to real-world conditions."<<endl;



    // 通过带有噪声的观测值，用距离交会推算未知点的近似坐标
    auto approximate_points = points;
    // 将未知点坐标清零，测试距离交会函数是否能从零开始正确推算
    for (auto& p : approximate_points)
        if (p.type_ == Point::UNKNOWN){
            p.x_ = 0.0; p.y_ = 0.0; // 清零未知点坐标
        }
    computeApproximatePoints(approximate_points, observations);

    // 平差计算
    Adjuster adjuster;
    if (adjuster.AdjusterSolve(approximate_points, observations)) {
        cout << "Adjustment succeeded!\n"
             << "Final cost: " << adjuster.summary_.final_cost << "\n";
    } else {
        cout << "Adjustment failed.\n";
    }
    cout << adjuster.summary_.FullReport() << "\n";

    // 写报告文件
    ofstream report(outDir + "/report.txt");
    report << "=== Adjustment Report ===\n\n"
           << "Final cost: " << adjuster.summary_.final_cost << "\n"
           << "Initial cost: " << adjuster.summary_.initial_cost << "\n"
           << "Iterations: " << adjuster.summary_.num_successful_steps << "\n\n"
           << "Adjusted coordinates:\n" << std::fixed << std::setprecision(2);
    for (const auto& p : approximate_points)
        report << "  " << p.id_ << " (" << (p.type_ == Point::CONTROL ? "control" : "unknown")
               << "): " << p.x_ << ", " << p.y_ << "\n";
    report.close();
    cout << "Report saved to " << outDir << "/report.txt\n";

    return 0;
}
