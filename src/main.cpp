#include "common_include.h"

#include "simulator.h"
#include "adjuster.h"
#include "point.h"
#include "observation.h"
#include "utility.h"

using namespace std;
using namespace geodetic_network_adjustment;

/**-------------------从main中提取出来的函数--------------------------- */
// 手动求导实现平差的版本
void Adjust_use_Evaluate(std::vector<geodetic_network_adjustment::Point> &approximate_points, std::vector<geodetic_network_adjustment::ObservationPtr> &observations, std::string &outDir);
// 自动求导实现平差的版本
void Adjust_use_AutoDiff(std::vector<geodetic_network_adjustment::Point> &approximate_points, std::vector<geodetic_network_adjustment::ObservationPtr> &observations, std::string &outDir);
// 载入 YAML 配置文件，实现点、观测值对象的实例化
void LoadYamlFile(const std::string& configPath, std::vector<Point>& points,  std::vector<ObservationPtr>& observations, Simulator& simulator, std::string& outDir, std::string& solverMode);


int main(int argc, char* argv[]) {
    string configPath = (argc >= 2) ? argv[1] : "config/network.yaml";

    std::vector<Point> points;
    std::vector<ObservationPtr> observations;
    Simulator simulator;
    string outDir = "result";
    string solverMode = "evaluate";

    try {
        LoadYamlFile(configPath, points, observations, simulator, outDir, solverMode);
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

    // 平差计算+输出报告
    if (solverMode == "autodiff")
        Adjust_use_AutoDiff(approximate_points, observations, outDir);
    else
        Adjust_use_Evaluate(approximate_points, observations, outDir);


    return 0;
}

void Adjust_use_Evaluate(std::vector<geodetic_network_adjustment::Point> &approximate_points, std::vector<geodetic_network_adjustment::ObservationPtr> &observations, std::string &outDir)
{
    // 平差计算
    Adjuster adjuster;
    // if (adjuster.AdjusterSolveAutoDiff(approximate_points, observations)) {
    if (adjuster.AdjusterSolveEvaluate(approximate_points, observations))
    {
        cout << "Adjustment succeeded😊! "
             << "Final cost: " << adjuster.summary_.final_cost << "\n";
    }
    else
    {
        cout << "Adjustment failed.\n";
    }
    // cout << adjuster.summary_.FullReport() << "\n";

    // 写报告文件——统一拼接字符串
    std::ostringstream oss;
    oss << "=== Adjustment Report ===\n\n"
        << "Final cost: " << adjuster.summary_.final_cost << "\n"
        << "Initial cost: " << adjuster.summary_.initial_cost << "\n"
        << "Iterations: " << adjuster.summary_.num_successful_steps << "\n\n"
        << "Adjusted coordinates:\n"
        << std::fixed << std::setprecision(2);
    for (const auto &p : approximate_points)
        oss << "  " << p.id_ << " (" << (p.type_ == Point::CONTROL ? "control" : "unknown")
            << "): " << p.x_ << ", " << p.y_ << "\n";

    oss << adjuster.reliability_report_;

    ofstream report(outDir + "/report.txt");
    report << oss.str();
    report.close();

    // 关键指标⭐⭐⭐直接输出到控制台！
    cout << "Report saved to " << outDir << "/report.txt\n"
         << "--- Key Metrics ---\n"
         << std::fixed << std::setprecision(6)
         << "Mean redundancy:  " << adjuster.mean_redundancy_ << "\n"
         << "Min redundancy:   " << adjuster.min_redundancy_ << "\n"
         << "Posterior σ₀ (mm): " << adjuster.posterior_sigma_mm_ << "\n"
         << std::setprecision(0)
         << "Total cost:       " << adjuster.total_cost_ << " RMB\n";
}

void Adjust_use_AutoDiff(std::vector<geodetic_network_adjustment::Point> &approximate_points, std::vector<geodetic_network_adjustment::ObservationPtr> &observations, std::string &outDir)
{
    Adjuster adjuster;
    if (!adjuster.AdjusterSolveAutoDiff(approximate_points, observations)) {
        cout << "Adjustment failed.\n";
        return;
    }
    cout << "Adjustment succeeded😊! "
         << "Final cost: " << adjuster.summary_.final_cost << "\n";

    // 计算待估参数个数（未知点 × 2）和自由度
    int nCols = 0;
    for (const auto& p : approximate_points)
        if (p.type_ == Point::UNKNOWN) nCols += 2;
    int dof = (int)observations.size() - nCols;

    // 计算总费用
    std::unordered_set<std::string> stations;
    double total_cost = 0;
    for (const auto& obs : observations) {
        if (obs->type() == "distance") {
            auto* d = static_cast<DistanceObservation*>(obs.get());
            total_cost += 50.0 + d->value_ * 0.1;
        } else if (obs->type() == "angle") {
            stations.insert(static_cast<AngleObservation*>(obs.get())->station_);
            total_cost += 80.0;
        }
    }
    total_cost += stations.size() * 500.0;

    // 验后单位权中误差 (mm)
    double posterior_sigma_mm = (dof > 0) ? std::sqrt(2.0 * adjuster.summary_.final_cost / dof) : 0.0;

    // 可靠性评估
    string reliabilityStr = computeReliability(approximate_points, observations);

    // 从可靠性报告字符串中解析 mean/min redundancy
    double mean_r = 0, min_r = 2.0;
    std::istringstream rss(reliabilityStr);
    for (string line; std::getline(rss, line); ) {
        if (auto pos = line.find("Mean redundancy:"); pos != string::npos)
            mean_r = std::stod(line.substr(pos + 16));
        else if (auto pos = line.find("Min redundancy:"); pos != string::npos)
            min_r = std::stod(line.substr(pos + 15));
    }

    // 写报告文件——统一拼接字符串
    std::ostringstream oss;
    oss << "=== Adjustment Report ===\n\n"
        << "Final cost: " << adjuster.summary_.final_cost << "\n"
        << "Initial cost: " << adjuster.summary_.initial_cost << "\n"
        << "Iterations: " << adjuster.summary_.num_successful_steps << "\n\n"
        << "Adjusted coordinates:\n"
        << std::fixed << std::setprecision(2);
    for (const auto& p : approximate_points)
        oss << "  " << p.id_ << " (" << (p.type_ == Point::CONTROL ? "control" : "unknown")
            << "): " << p.x_ << ", " << p.y_ << "\n";
    oss << reliabilityStr
        << std::fixed << std::setprecision(6)
        << "Posterior σ₀ (mm):        " << posterior_sigma_mm << "\n"
        << std::setprecision(0)
        << "Total survey cost💴: " << total_cost << " RMB\n";

    ofstream report(outDir + "/report.txt");
    report << oss.str();
    report.close();

    // 关键指标⭐⭐⭐直接输出到控制台！
    cout << "Report saved to " << outDir << "/report.txt\n"
         << "--- Key Metrics ---\n"
         << std::fixed << std::setprecision(6)
         << "Mean redundancy:  " << mean_r << "\n"
         << "Min redundancy:   " << min_r << "\n"
         << "Posterior σ₀ (mm): " << posterior_sigma_mm << "\n"
         << std::setprecision(0)
         << "Total cost:       " << total_cost << " RMB\n";
}

void LoadYamlFile(const std::string& configPath,
                std::vector<Point>& points,
                std::vector<ObservationPtr>& observations,
                Simulator& simulator,
                std::string& outDir,
                std::string& solverMode) {
    YAML::Node root = YAML::LoadFile(configPath);

    // 从配置文件读取输出路径和解算模式
    outDir = root["output"]["path"].as<string>(outDir);
    solverMode = root["solver"]["mode"].as<string>(solverMode);
    filesystem::create_directories(outDir);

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
}