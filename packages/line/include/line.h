#define _USE_MATH_DEFINES
#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <set>
#include <complex>
#include <tuple>

// 暂时缺少加速度和加加速度约束的代码

// 点集
struct Point2D
{
    double x, y;
    Point2D(double x = 0, double y = 0) : x(x), y(y) {}
};

// 轨迹多项式系数
struct TrajectoryData
{
    std::vector<std::vector<double>> pos;
    std::vector<std::vector<double>> vel;
    std::vector<std::vector<double>> acc;
    std::vector<std::vector<double>> jerk;
    std::vector<double> snap;

    void clear()
    {
        pos.clear();
        vel.clear();
        acc.clear();
        jerk.clear();
        snap.clear();
    }
};

// 多项式求值函数
static double polyval(const std::vector<double> &coeffs, double x);
// 翻转向量
static std::vector<double> flip(const std::vector<double> &vec);

// 二次/三次方程求解
double solve_poly_posroot(const std::vector<double> &coeff);

class TrajectoryPlanner
{
private:
    double T; // 插补周期

public:
    TrajectoryPlanner(double interpolation_period) : T(interpolation_period) {}

    // 三阶轨迹规划
    std::tuple<double, std::vector<double>, TrajectoryData> threeOrderPTP(double s_max, double v_max, double a_max, double j_max);

    // 四阶轨迹规划
    std::tuple<double, std::vector<double>, TrajectoryData> fourOrderPTP(double s_max, double v_max, double a_max, double j_max, double d_max);
};

// 优化相关结构体
class OptimizationTime
{
public:
    // 时间片序列
    std::vector<double> bp1, bp2;
    // 位置序列
    std::vector<std::vector<double>> p1x, p2x, p1y, p2y;
    // 过渡时间
    double t_tran;
    // 罚函数系数，典型值为1e6
    double mu = 1e6;
    // 插补周期
    double T;
    // 最大迭代次数，典型值为50
    int maxIter = 50;

    // 内层优化：计算多项式及一二阶导数
    void f_poly(double x, const std::vector<double> &bp,
                const std::vector<std::vector<double>> &coeffs,
                double &y, double &dy, double &d2y);

    // 内层优化：目标函数及梯度及Hessian矩阵
    void obj_t_grad_hess(double t, double &y, double &grad, double &hess);

    // 内层优化主函数：求解最小过度误差
    std::pair<double, double> inner_newton(double x);

    // 外层优化：带罚项的目标函数
    double obj_with_penalty(double t);

    // 外层优化主函数：求解最大过渡时间
    void outer_newton();

    // 时间圆整
    void Time_round();
};

// 主要的轨迹规划类
class ContinuousTrajectoryPlanner
{
private:
    TrajectoryPlanner planner;
    std::vector<Point2D> trajectory_points;
    double T;

public:
    ContinuousTrajectoryPlanner(const std::vector<Point2D> &points, double interpolation_period)
        : trajectory_points(points), T(interpolation_period), planner(interpolation_period) {}

    void planTrajectory(double v_max_f, double a_max_f, double j_max_f, double d_max_f);

private:
    // 合并向量多项式计算函数
    std::tuple<double, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>>
    Combine_polyCalc(int idx, const TrajectoryData &M, double t_cal);

    // 合并时间向量函数
    std::tuple<std::vector<double>, TrajectoryData, TrajectoryData> combineTimeVectors(
        const std::vector<double> &t1_f, const std::vector<double> &t2_f, double t_tran_f,
        const TrajectoryData &X_1, const TrajectoryData &X_2,
        const TrajectoryData &Y_1, const TrajectoryData &Y_2);

    // 插补点生成
    void generateTrajectoryValues(const std::vector<double> &t_segments_t,
                                  const TrajectoryData &X_t, const TrajectoryData &Y_t);
};