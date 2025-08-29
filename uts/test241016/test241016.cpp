#include <line.h>
#include <chrono>
#include <cstdlib>
using namespace std;

int main()
{
    // 记录开始时间
    auto start = std::chrono::high_resolution_clock::now();
    // 定义轨迹点
    std::vector<Point2D> trajectory_points = {
        {0.142793, 0.137486},
        {0.143353, 0.138025},
        {0.155318, 0.125598},
        {0.155318, -0.1329},
        {0.118655, -0.1695},
        {0.009576, -0.1695},
        {0.01, -0.177}};

    // 定义参数
    double v_max_f = 0.35; // 最大速度 (m/s)
    double a_max_f = 20;   // 最大加速度 (m/s?)
    double j_max_f = 2e3;  // 最大加加速度 (m/s?)
    double d_max_f = 2e4;  // 最大加加加速度 (m/s?)
    double T = 25e-6;      // 插补周期 (s)

    // 创建轨迹规划器并执行规划
    ContinuousTrajectoryPlanner planner(trajectory_points, T);
    planner.planTrajectory(v_max_f, a_max_f, j_max_f, d_max_f);

    // 记录结束时间
    auto end = std::chrono::high_resolution_clock::now();
    
    // 或者以毫秒显示
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    std::cout << "Calculation Time: " << ms.count() << " ms" << std::endl;

    system("pause");

    return 0;
}
