#include <line.h>

// 暂时缺少加速度和加加速度约束的代码

// 多项式求值函数
static double polyval(const std::vector<double> &coeffs, double x)
{
    double result = 0.0;
    double x_power = 1.0;
    for (double coeff : coeffs)
    {
        result += coeff * x_power;
        x_power *= x;
    }
    return result;
}

// 翻转向量
static std::vector<double> flip(const std::vector<double> &vec)
{
    std::vector<double> flipped(vec.rbegin(), vec.rend());
    return flipped;
}

// 二次/三次方程求解
double solve_poly_posroot(const std::vector<double> &coeff)
{
    int n = coeff.size();
    std::vector<double> roots_real;

    if (n == 3)
    {
        // -------------------
        // 二次方程: a t^2 + b t + c = 0
        // -------------------
        double a = coeff[0];
        double b = coeff[1];
        double c = coeff[2];
        double disc = b * b - 4 * a * c;

        if (disc >= 0)
        {
            double r1 = (-b + std::sqrt(disc)) / (2 * a);
            double r2 = (-b - std::sqrt(disc)) / (2 * a);
            roots_real.push_back(r1);
            roots_real.push_back(r2);
        }
    }
    else if (n == 4)
    {
        // -------------------
        // 三次方程: a t^3 + b t^2 + c t + d = 0
        // 使用 Cardano 公式
        // -------------------
        double a = coeff[0];
        double b = coeff[1];
        double c = coeff[2];
        double d = coeff[3];

        // 标准化
        double A = b / a;
        double B = c / a;
        double C = d / a;

        // 降次三次
        double p = B - A * A / 3.0;
        double q = 2 * A * A * A / 27.0 - A * B / 3.0 + C;

        // 判别式
        double Delta = (q / 2.0) * (q / 2.0) + (p / 3.0) * (p / 3.0) * (p / 3.0);

        if (Delta > 0)
        {
            // 一个实根
            double u = std::cbrt(-q / 2.0 + std::sqrt(Delta));
            double v = std::cbrt(-q / 2.0 - std::sqrt(Delta));
            double x1 = u + v;
            double t1 = x1 - A / 3.0;
            roots_real.push_back(t1);
        }
        else if (std::fabs(Delta) < 1e-12)
        {
            // 多重实根
            double u = std::cbrt(-q / 2.0);
            double x1 = 2 * u;
            double x2 = -u;
            roots_real.push_back(x1 - A / 3.0);
            roots_real.push_back(x2 - A / 3.0);
        }
        else
        {
            // 三个实根
            double m = 2 * std::sqrt(-p / 3.0);
            double phi = std::acos(-q / (2.0 * std::sqrt(-(p * p * p) / 27.0)));
            double x1 = m * std::cos(phi / 3.0);
            double x2 = m * std::cos((phi + 2 * M_PI) / 3.0);
            double x3 = m * std::cos((phi + 4 * M_PI) / 3.0);
            roots_real.push_back(x1 - A / 3.0);
            roots_real.push_back(x2 - A / 3.0);
            roots_real.push_back(x3 - A / 3.0);
        }
    }
    else
    {
        throw std::invalid_argument("只支持二次或三次方程");
    }

    // 取正实数解中最小的
    double root_pos = std::numeric_limits<double>::infinity();
    for (double r : roots_real)
    {
        if (std::fabs(r - std::real(r)) < 1e-12 && r > 0)
        {
            root_pos = std::min(root_pos, r);
        }
    }

    if (root_pos == std::numeric_limits<double>::infinity())
    {
        return 0.0; // 没有正实根
    }
    return root_pos;
}

// 三阶轨迹规划
std::tuple<double, std::vector<double>, TrajectoryData> TrajectoryPlanner::threeOrderPTP(
    double s_max, double v_max, double a_max, double j_max)
{

    // 确定最大加加速度时间段 (tj)
    double tj_s = std::pow(s_max / (2 * j_max), 1.0 / 3.0);
    double tj_v = std::sqrt(v_max / j_max);
    double tj_a = a_max / j_max;
    double tj = std::min({tj_s, tj_v, tj_a});

    double sj = 2 * j_max * tj * tj * tj;

    // 确定最大加速度时间段 (ta)
    std::vector<double> coeff_tas = {2 * j_max * tj * tj * tj - s_max, 3 * j_max * tj * tj, j_max * tj};
    double ta_s = solve_poly_posroot(coeff_tas);
    double ta_v = v_max / (j_max * tj) - tj;
    double ta = std::min(ta_s, ta_v);
    if (ta <= T / 2)
        ta = 0;

    double sa = 0;
    if (ta > T / 2)
    {
        sa = (3 * tj * tj * ta + tj * ta * ta) * j_max;
    }

    // 确定最大速度时间段 (tv)
    double tv = (s_max - sj - sa) / v_max;

    // 时间圆整
    auto roundTime = [this](double t) -> double
    {
        double N = t / T;
        if (std::abs(N - std::round(N)) < 1e-9)
        {
            return T * std::round(N);
        }
        else
        {
            return T * std::ceil(N);
        }
    };

    double tj_round = roundTime(tj);
    double ta_round = roundTime(ta);
    double tv_round = roundTime(tv);

    std::vector<double> t = {tj, ta, tj, tv, tj, ta, tj};
    std::vector<double> t_round = {tj_round, ta_round, tj_round, tv_round,
                                   tj_round, ta_round, tj_round};

    double t_acc = 2 * tj_round + ta_round;

    // 计算多项式
    TrajectoryData result;
    double a0 = 0, v0 = 0, p0 = 0;
    int index_n = 0;

    for (int index = 0; index < 7; index++)
    {
        double t0;
        if ((index % 2) == 0)
        {
            t0 = tj_round;
        }
        else if ((index % 4) == 1)
        {
            t0 = ta_round;
        }
        else if (index == 3)
        {
            t0 = tv_round;
        }

        if (t_round[index] <= 0)
            continue;

        double j0 = 0;
        if (index == 0 || index == 6)
        {
            j0 = j_max;
        }
        else if (index == 2 || index == 4)
        {
            j0 = -j_max;
        }

        // 计算多项式系数
        std::vector<double> accel = {a0, j0};
        std::vector<double> vel = {v0, a0, j0 / 2.0};
        std::vector<double> pos = {p0, v0, a0 / 2.0, j0 / 6.0};

        double a0_b = a0;
        a0 = polyval(flip(accel), t[index]);
        double v0_b = v0;
        v0 = polyval(flip(vel), t[index]);
        double p0_b = p0;
        p0 = polyval(flip(pos), t[index]);

        double phi_n = (p0 - p0_b) / (polyval(flip(pos), t0) - p0_b);

        // 存储圆整后的多项式系数
        result.jerk.push_back({j0 * phi_n, 0});
        result.acc.push_back({a0_b * phi_n, j0 * phi_n, 0});
        result.vel.push_back({v0_b * phi_n, a0_b * phi_n, j0 / 2.0 * phi_n, 0});
        result.pos.push_back({p0_b, v0_b * phi_n, a0_b / 2.0 * phi_n, j0 / 6.0 * phi_n, 0});
        result.snap.push_back(0);

        index_n++;
    }

    // 移除零长度段
    std::vector<double> t_final;
    for (double time : t_round)
    {
        if (time > 0)
            t_final.push_back(time);
    }

    return std::make_tuple(t_acc, t_final, result);
}

// 四阶轨迹规划
std::tuple<double, std::vector<double>, TrajectoryData> TrajectoryPlanner::fourOrderPTP(
    double s_max, double v_max, double a_max, double j_max, double d_max)
{

    // 确定最大加加速度斜率时间段 (td)
    double td_s = std::pow(s_max / (8 * d_max), 1.0 / 4.0);
    double td_v = std::pow(v_max / (2 * d_max), 1.0 / 3.0);
    double td_a = std::sqrt(a_max / d_max);
    double td_j = j_max / d_max;

    double td = std::min({td_s, td_v, td_a, td_j});
    double sd = 8 * d_max * std::pow(td, 4);

    // 确定最大加加速度时间段 (tj)
    std::vector<double> coeff_tjs = {8 * d_max * std::pow(td, 4) - s_max, 16 * d_max * std::pow(td, 3), 10 * d_max * td * td, 2 * d_max * td};
    double tj_s = solve_poly_posroot(coeff_tjs);
    std::vector<double> coeff_tjv = {2 * d_max * std::pow(td, 3) - v_max, 3 * d_max * td * td, d_max * td};
    double tj_v = solve_poly_posroot(coeff_tjv);
    double tj_a = a_max / (d_max * td) - td;
    double tj = std::min({tj_s, tj_v, tj_a});
    if (tj <= T / 2)
        tj = 0;

    double sj = 0;
    if (tj > T / 2)
    {
        sj = (2 * td * std::pow(tj, 3) + 10 * td * td * tj * tj + 16 * std::pow(td, 3) * tj) * d_max;
    }

    // 确定最大加速度时间段 (ta)
    std::vector<double> coeff_tas = {d_max * td * tj + d_max * td * td, 3 * d_max * td * tj * tj + 9 * d_max * td * td * tj + 6 * d_max * std::pow(td, 3), 2 * d_max * td * std::pow(tj, 3) + 10 * d_max * td * td * tj * tj + 16 * d_max * std::pow(td, 3) * tj + 8 * d_max * std::pow(td, 4) - s_max};
    double ta_s = solve_poly_posroot(coeff_tas);
    double ta_v = (v_max - (2 * d_max * std::pow(td, 3) + 3 * d_max * td * td * tj + d_max * td * tj * tj)) / (d_max * td * tj + d_max * td * td);
    double ta = std::min(ta_s, ta_v);
    if (ta <= T / 2)
        ta = 0;

    double sa = 0;
    if (ta > T / 2)
    {
        sa = (td * tj * ta * ta + td * td * ta * ta + 3 * td * tj * tj * ta + 9 * td * td * tj * ta + 6 * std::pow(td, 3) * ta) * d_max;
    }

    // 确定最大速度时间段 (tv)
    double tv = (s_max - sd - sj - sa) / v_max;
    if (ta < T / 2)
        ta = 0;

    // 时间圆整
    auto roundTime = [this](double t) -> double
    {
        double N = t / T;
        if (std::abs(N - std::round(N)) < 1e-9)
        {
            return T * std::round(N);
        }
        else
        {
            return T * std::ceil(N);
        }
    };

    double td_round = roundTime(td);
    double tj_round = roundTime(tj);
    double ta_round = roundTime(ta);
    double tv_round = roundTime(tv);

    std::vector<double> t_round = {td_round, tj_round, td_round, ta_round, td_round,
                                   tj_round, td_round, tv_round, td_round, tj_round,
                                   td_round, ta_round, td_round, tj_round, td_round};

    double t_acc = 4 * td_round + 2 * tj_round + ta_round;

    // 计算多项式
    TrajectoryData result;
    double j0 = 0, a0 = 0, v0 = 0, p0 = 0;
    int index_n = 0;

    std::vector<double> t = {td, tj, td, ta, td, tj, td, tv, td, tj, td, ta, td, tj, td};

    for (int index = 0; index < 15; index++)
    {
        double t0;
        if ((index % 2) == 0)
        {
            t0 = td_round;
        }
        else if ((index % 4) == 1)
        {
            t0 = tj_round;
        }
        else if ((index % 8) == 3)
        {
            t0 = ta_round;
        }
        else if (index == 7)
        {
            t0 = tv_round;
        }

        if (t0 <= 0)
            continue;

        double d0 = 0;
        if (index == 0 || index == 6 || index == 10 || index == 12)
        {
            d0 = d_max;
        }
        else if (index == 2 || index == 4 || index == 8 || index == 14)
        {
            d0 = -d_max;
        }

        // 计算多项式系数
        std::vector<double> jerk = {j0, d0};
        std::vector<double> accel = {a0, j0, d0 / 2.0};
        std::vector<double> vel = {v0, a0, j0 / 2.0, d0 / 6.0};
        std::vector<double> pos = {p0, v0, a0 / 2.0, j0 / 6.0, d0 / 24.0};

        double j0_b = j0;
        j0 = polyval(flip(jerk), t[index]);
        double a0_b = a0;
        a0 = polyval(flip(accel), t[index]);
        double v0_b = v0;
        v0 = polyval(flip(vel), t[index]);
        double p0_b = p0;
        p0 = polyval(flip(pos), t[index]);

        double phi_n = (p0 - p0_b) / (polyval(flip(pos), t0) - p0_b);

        // 存储圆整后的多项式系数
        result.snap.push_back(d0 * phi_n);
        result.jerk.push_back({j0_b * phi_n, d0 * phi_n});
        result.acc.push_back({a0_b * phi_n, j0_b * phi_n, d0 / 2.0 * phi_n});
        result.vel.push_back({v0_b * phi_n, a0_b * phi_n, j0_b / 2.0 * phi_n, d0 / 6.0 * phi_n});
        result.pos.push_back({p0_b, v0_b * phi_n, a0_b / 2.0 * phi_n,
                              j0_b / 6.0 * phi_n, d0 / 24.0 * phi_n});

        index_n++;
    }

    // 移除零长度段
    std::vector<double> t_final;
    for (double time : t_round)
    {
        if (time > 0)
            t_final.push_back(time);
    }

    return std::make_tuple(t_acc, t_final, result);
}

// 内层优化：计算多项式及一二阶导数
void OptimizationTime::f_poly(double x, const std::vector<double> &bp,
                              const std::vector<std::vector<double>> &coeffs,
                              double &y, double &dy, double &d2y)
{
    // 计算分段断点
    std::vector<double> breakpoint(bp.size() + 1, 0.0);
    for (size_t i = 0; i < bp.size(); i++)
        breakpoint[i + 1] = breakpoint[i] + bp[i];

    // 找到分段索引
    int index_bp = 0;
    for (size_t i = 0; i < breakpoint.size(); i++)
    {
        if (x >= breakpoint[i])
            index_bp = i;
    }
    if (index_bp >= (int)coeffs.size())
        index_bp = coeffs.size() - 1;

    double xx = x - breakpoint[index_bp];

    // 系数从低次到高次，需要翻转
    std::vector<double> c = coeffs[index_bp];
    std::reverse(c.begin(), c.end());

    // 多项式值
    y = 0;
    for (double a : c)
    {
        y = y * xx + a;
    }

    // 一阶导数
    std::vector<double> p;
    for (size_t i = 0; i < c.size() - 1; i++)
    {
        p.push_back(c[i] * (c.size() - 1 - i));
    }

    dy = 0;
    for (double a : p)
    {
        dy = dy * xx + a;
    }

    // 二阶导数
    std::vector<double> p2;
    for (size_t i = 0; i < p.size() - 1; i++)
    {
        p2.push_back(p[i] * (p.size() - 1 - i));
    }

    d2y = 0;
    for (double a : p2)
    {
        d2y = d2y * xx + a;
    }
}

// 内层优化：目标函数及梯度及Hessian矩阵
void OptimizationTime::obj_t_grad_hess(double t, double &y, double &grad, double &hess)
{
    double f1, df1, d2f1;
    double f2, df2, d2f2;
    double g1, dg1, d2g1;
    double g2, dg2, d2g2;

    f_poly(t_tran - t, bp1, p1x, f1, df1, d2f1);
    f_poly(t, bp2, p2x, f2, df2, d2f2);
    f_poly(t_tran - t, bp1, p1y, g1, dg1, d2g1);
    f_poly(t, bp2, p2y, g2, dg2, d2g2);

    double A = f1 + f2;
    double B = g1 + g2;
    double A1 = -df1 + df2;
    double A2 = d2f1 + d2f2;
    double B1 = -dg1 + dg2;
    double B2 = d2g1 + d2g2;

    y = 1e6 * (A * A + B * B) - 1;
    grad = 2e6 * (A * A1 + B * B1);
    hess = 2e6 * ((A1 * A1 + A * A2) + (B1 * B1 + B * B2));
}

// 内层优化求解最小过度误差
std::pair<double, double> OptimizationTime::inner_newton(double x)
{
    double t = x / 2.0;
    double fval = 0, grad = 0, hess = 0;

    for (int k = 0; k < maxIter; k++)
    {
        obj_t_grad_hess(t, fval, grad, hess);
        double delta = grad / hess;
        double t_new = t - delta;
        if (std::fabs(t_new - t) < T / 2)
        {
            t = t_new;
            break;
        }
        t = t_new;
    }

    return {t, fval};
}

// 外层优化：带罚项的目标函数
double OptimizationTime::obj_with_penalty(double t)
{
    double f_obj = -t;
    auto [t_star, c] = inner_newton(t);
    double penalty = mu * std::max(0.0, c) * std::max(0.0, c) + 10;
    return f_obj + penalty;
}

// 外层优化：求解最大过渡时间
void OptimizationTime::outer_newton()
{
    double t = t_tran;

    for (int k = 0; k < maxIter; k++)
    {
        // 数值梯度和Hessian矩阵
        double h = 1e-8;
        double f1 = obj_with_penalty(t - h);
        double f2 = obj_with_penalty(t + h);
        double g = (f2 - f1) / (2 * h);

        double g1 = obj_with_penalty(t - h);
        double g2 = obj_with_penalty(t);
        double g3 = obj_with_penalty(t + h);
        double H = (g3 - 2 * g2 + g1) / (h * h);

        if (H <= 0)
            H = std::fabs(H) + 1e-6;
        double step = g / H;
        double t_new = t - step;

        // 限定区间 [0, t_tran]
        t_new = std::max(0.0, std::min(t_tran, t_new));

        if (std::fabs(t_new - t) < T / 2)
        {
            t = t_new;
            break;
        }
        t = t_new;
    }

    t_tran = t;
}

// 时间圆整
void OptimizationTime::Time_round()
{
    double Ntran = t_tran / T;
    if (std::abs(Ntran - std::round(Ntran)) > 1e-9)
    {
        t_tran = T * std::floor(Ntran);
    }
    else
    {
        t_tran = T * std::round(Ntran);
    }
}

// 轨迹规划主函数
void ContinuousTrajectoryPlanner::planTrajectory(double v_max_f, double a_max_f, double j_max_f, double d_max_f)
{
    auto start = std::chrono::high_resolution_clock::now();

    int num_segments = trajectory_points.size() - 1;
    std::vector<double> s_max(num_segments);
    std::vector<Point2D> direction(num_segments);

    // 计算每段轨迹的距离和方向
    for (int i = 0; i < num_segments; i++)
    {
        double dx = trajectory_points[i + 1].x - trajectory_points[i].x;
        double dy = trajectory_points[i + 1].y - trajectory_points[i].y;
        s_max[i] = std::sqrt(dx * dx + dy * dy);
        direction[i] = Point2D(dx / s_max[i], dy / s_max[i]);
    }

    // 计算每段的速度、加速度、加加速度限制
    std::vector<double> v_max(num_segments), a_max(num_segments);
    std::vector<double> j_max(num_segments), d_max(num_segments);

    for (int i = 0; i < num_segments; i++)
    {
        double sum_abs_dir = std::abs(direction[i].x) + std::abs(direction[i].y);
        double max_abs_dir = std::max(std::abs(direction[i].x), std::abs(direction[i].y));

        v_max[i] = v_max_f / sum_abs_dir;
        a_max[i] = a_max_f / max_abs_dir;
        j_max[i] = j_max_f / max_abs_dir;
        d_max[i] = d_max_f / max_abs_dir;
    }

    // 初始化总时间和轨迹数据
    double total_time = 0;
    std::vector<double> t_segments_t;
    TrajectoryData X_t, Y_t;

    double t_acc_f = 0, t_acc_b = 0;
    std::vector<double> t_segments_f, t_segments_b;
    TrajectoryData X_t_f, Y_t_f, X_t_b, Y_t_b;

    // 遍历每段轨迹
    for (int index = 0; index < num_segments; index++)
    {
        if (index != 0)
        {
            X_t_f = X_t_b;
            Y_t_f = Y_t_b;
            t_segments_f = t_segments_b;
            t_acc_f = t_acc_b;
        }

        // 调用轨迹规划函数
        if (index == 0 || index == num_segments - 1)
        {
            // 使用四阶轨迹规划
            auto [t_acc, t_segments, traj_data] = planner.fourOrderPTP(
                s_max[index], v_max[index], a_max[index], j_max[index], d_max[index]);

            t_acc_b = t_acc;
            t_segments_b = t_segments;

            // 转换到X-Y坐标系
            for (size_t j = 0; j < traj_data.pos.size(); j++)
            {
                std::vector<double> pos_x(traj_data.pos[j].size());
                std::vector<double> pos_y(traj_data.pos[j].size());
                std::vector<double> vel_x(traj_data.vel[j].size());
                std::vector<double> vel_y(traj_data.vel[j].size());
                std::vector<double> acc_x(traj_data.acc[j].size());
                std::vector<double> acc_y(traj_data.acc[j].size());
                std::vector<double> jerk_x(traj_data.jerk[j].size());
                std::vector<double> jerk_y(traj_data.jerk[j].size());

                for (size_t k = 0; k < traj_data.pos[j].size(); k++)
                {
                    pos_x[k] = traj_data.pos[j][k] * direction[index].x;
                    pos_y[k] = traj_data.pos[j][k] * direction[index].y;
                    vel_x[k] = traj_data.vel[j][k] * direction[index].x;
                    vel_y[k] = traj_data.vel[j][k] * direction[index].y;
                    acc_x[k] = traj_data.acc[j][k] * direction[index].x;
                    acc_y[k] = traj_data.acc[j][k] * direction[index].y;
                    jerk_x[k] = traj_data.jerk[j][k] * direction[index].x;
                    jerk_y[k] = traj_data.jerk[j][k] * direction[index].y;
                }

                // 添加起始位置偏移
                pos_x[0] += trajectory_points[index].x;
                pos_y[0] += trajectory_points[index].y;

                X_t_b.pos.push_back(pos_x);
                Y_t_b.pos.push_back(pos_y);
                X_t_b.vel.push_back(vel_x);
                Y_t_b.vel.push_back(vel_y);
                X_t_b.acc.push_back(acc_x);
                Y_t_b.acc.push_back(acc_y);
                X_t_b.jerk.push_back(jerk_x);
                Y_t_b.jerk.push_back(jerk_y);
                X_t_b.snap.push_back(traj_data.snap[j] * direction[index].x);
                Y_t_b.snap.push_back(traj_data.snap[j] * direction[index].y);
            }
        }
        else
        {
            // 使用三阶轨迹规划
            auto [t_acc, t_segments, traj_data] = planner.threeOrderPTP(
                s_max[index], v_max[index], a_max[index], j_max[index]);

            t_acc_b = t_acc;
            t_segments_b = t_segments;

            // 转换到X-Y坐标系
            for (size_t j = 0; j < traj_data.pos.size(); j++)
            {
                std::vector<double> pos_x(traj_data.pos[j].size());
                std::vector<double> pos_y(traj_data.pos[j].size());
                std::vector<double> vel_x(traj_data.vel[j].size());
                std::vector<double> vel_y(traj_data.vel[j].size());
                std::vector<double> acc_x(traj_data.acc[j].size());
                std::vector<double> acc_y(traj_data.acc[j].size());
                std::vector<double> jerk_x(traj_data.jerk[j].size());
                std::vector<double> jerk_y(traj_data.jerk[j].size());

                for (size_t k = 0; k < traj_data.pos[j].size(); k++)
                {
                    pos_x[k] = traj_data.pos[j][k] * direction[index].x;
                    pos_y[k] = traj_data.pos[j][k] * direction[index].y;
                    vel_x[k] = traj_data.vel[j][k] * direction[index].x;
                    vel_y[k] = traj_data.vel[j][k] * direction[index].y;
                    acc_x[k] = traj_data.acc[j][k] * direction[index].x;
                    acc_y[k] = traj_data.acc[j][k] * direction[index].y;
                    jerk_x[k] = traj_data.jerk[j][k] * direction[index].x;
                    jerk_y[k] = traj_data.jerk[j][k] * direction[index].y;
                }

                // 添加起始位置偏移
                pos_x[0] += trajectory_points[index].x;
                pos_y[0] += trajectory_points[index].y;

                X_t_b.pos.push_back(pos_x);
                Y_t_b.pos.push_back(pos_y);
                X_t_b.vel.push_back(vel_x);
                Y_t_b.vel.push_back(vel_y);
                X_t_b.acc.push_back(acc_x);
                Y_t_b.acc.push_back(acc_y);
                X_t_b.jerk.push_back(jerk_x);
                Y_t_b.jerk.push_back(jerk_y);
                X_t_b.snap.push_back(0);
                Y_t_b.snap.push_back(0);
            }
        }

        // 轨迹段连接和优化
        if (index != 0)
        {
            // 准备优化数据
            OptimizationTime opt_data;
            opt_data.bp1 = t_segments_f;
            opt_data.bp2 = t_segments_b;
            opt_data.p1x = X_t_f.pos;
            opt_data.p2x = X_t_b.pos;
            opt_data.p1y = Y_t_f.pos;
            opt_data.p2y = Y_t_b.pos;
            opt_data.T = T;
            opt_data.t_tran = std::min(t_acc_f, t_acc_b);

            // 内部优化
            auto [t_star, minc] = opt_data.inner_newton(opt_data.t_tran);

            if (minc > 0)
            {
                // 外部优化
                opt_data.outer_newton();
            }

            opt_data.Time_round();

            // 合并时间向量和轨迹数据
            std::tie(t_segments_t, X_t, Y_t) = combineTimeVectors(t_segments_t, t_segments_b, opt_data.t_tran, X_t, X_t_b, Y_t, Y_t_b);
        }
        else
        {
            // 第一段轨迹，直接添加
            t_segments_t.insert(t_segments_t.end(), t_segments_b.begin(), t_segments_b.end());
            X_t.pos.insert(X_t.pos.end(), X_t_b.pos.begin(), X_t_b.pos.end());
            Y_t.pos.insert(Y_t.pos.end(), Y_t_b.pos.begin(), Y_t_b.pos.end());
            X_t.vel.insert(X_t.vel.end(), X_t_b.vel.begin(), X_t_b.vel.end());
            Y_t.vel.insert(Y_t.vel.end(), Y_t_b.vel.begin(), Y_t_b.vel.end());
            X_t.acc.insert(X_t.acc.end(), X_t_b.acc.begin(), X_t_b.acc.end());
            Y_t.acc.insert(Y_t.acc.end(), Y_t_b.acc.begin(), Y_t_b.acc.end());
            X_t.jerk.insert(X_t.jerk.end(), X_t_b.jerk.begin(), X_t_b.jerk.end());
            Y_t.jerk.insert(Y_t.jerk.end(), Y_t_b.jerk.begin(), Y_t_b.jerk.end());
            X_t.snap.insert(X_t.snap.end(), X_t_b.snap.begin(), X_t_b.snap.end());
            Y_t.snap.insert(Y_t.snap.end(), Y_t_b.snap.begin(), Y_t_b.snap.end());
        }
    }

    // 生成时间序列和轨迹值
    generateTrajectoryValues(t_segments_t, X_t, Y_t);

    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
    std::cout << "优化执行时间: " << duration.count() / 1000000.0 << " s" << std::endl;
}

// 合并向量多项式计算函数
std::tuple<double, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>>
ContinuousTrajectoryPlanner::Combine_polyCalc(int idx, const TrajectoryData &M, double t_cal)
{
    double s_cal = M.snap[idx];

    std::vector<double> j_coeffs = flip(M.jerk[idx]);
    double j0 = polyval(j_coeffs, t_cal);

    std::vector<double> a_coeffs = flip(M.acc[idx]);
    double a0 = polyval(a_coeffs, t_cal);

    std::vector<double> v_coeffs = flip(M.vel[idx]);
    double v0 = polyval(v_coeffs, t_cal);

    std::vector<double> p_coeffs = flip(M.pos[idx]);
    double p0 = polyval(p_coeffs, t_cal);

    std::vector<double> j_cal = {j0, s_cal};
    std::vector<double> a_cal = {a0, j0, s_cal / 2.0};
    std::vector<double> v_cal = {v0, a0, j0 / 2.0, s_cal / 6.0};
    std::vector<double> p_cal = {p0, v0, a0 / 2.0, j0 / 6.0, s_cal / 24.0};

    return std::make_tuple(s_cal, j_cal, a_cal, v_cal, p_cal);
}

// 合并时间向量函数
std::tuple<std::vector<double>, TrajectoryData, TrajectoryData> ContinuousTrajectoryPlanner::combineTimeVectors(
    const std::vector<double> &t1_f, const std::vector<double> &t2_f, double t_tran_f,
    const TrajectoryData &X_1, const TrajectoryData &X_2,
    const TrajectoryData &Y_1, const TrajectoryData &Y_2)
{
    TrajectoryData X_t, Y_t;

    // 将时间转换为整数步数
    std::vector<int> t1(t1_f.size()), t2(t2_f.size());
    for (size_t i = 0; i < t1_f.size(); i++)
    {
        t1[i] = static_cast<int>(std::round(t1_f[i] / T));
    }
    for (size_t i = 0; i < t2_f.size(); i++)
    {
        t2[i] = static_cast<int>(std::round(t2_f[i] / T));
    }
    int t_tran = static_cast<int>(std::round(t_tran_f / T));

    int T1 = std::accumulate(t1.begin(), t1.end(), 0);
    int T2 = std::accumulate(t2.begin(), t2.end(), 0);

    // 检查重叠时间是否有效
    if (t_tran > T1 || t_tran > T2)
    {
        throw std::runtime_error("重叠时间不能超过任一向量总时间");
    }

    // 计算重叠开始和结束时间
    int overlap_start = T1 - t_tran;
    int overlap_end = T1;

    // 构建包含0的累加和向量
    std::vector<int> cum_t1_all = {0};
    int sum = 0;
    for (int t : t1)
    {
        sum += t;
        cum_t1_all.push_back(sum);
    }

    std::vector<int> cum_t2_all = {0};
    sum = 0;
    for (int t : t2)
    {
        sum += t;
        cum_t2_all.push_back(sum);
    }

    // 收集所有分段点
    std::set<int> points_set;
    // points_set.insert(0); // 起始点

    // 第一部分：t1中不超过overlap_start的点
    for (int point : cum_t1_all)
    {
        if (point <= overlap_start)
        {
            points_set.insert(point);
        }
    }

    // 添加重叠起始点
    points_set.insert(overlap_start);

    // 重叠部分：t1在(overlap_start, overlap_end)之间的点
    for (int point : cum_t1_all)
    {
        if (point > overlap_start && point < overlap_end)
        {
            points_set.insert(point);
        }
    }

    // 重叠部分：t2中不超过t_tran的点（映射到绝对时间）
    for (int point : cum_t2_all)
    {
        if (point < t_tran)
        {
            points_set.insert(point + overlap_start);
        }
    }

    // 添加重叠结束点
    points_set.insert(overlap_end);

    // 第三部分：t2中超过t_tran的点（映射到绝对时间）
    for (int point : cum_t2_all)
    {
        if (point > t_tran)
        {
            points_set.insert(point - t_tran + overlap_end);
        }
    }

    // 排序去重
    std::vector<int> points(points_set.begin(), points_set.end());

    // 计算每个区间的时间长度
    std::vector<double> t_combined;
    for (size_t i = 0; i < points.size() - 1; i++)
    {
        t_combined.push_back((points[i + 1] - points[i]) * T);
    }

    // 处理每个区间
    int num_intervals = t_combined.size();

    for (int i = 0; i < num_intervals; i++)
    {
        int p_i = points[i];
        int p_next = points[i + 1];

        if (p_next <= overlap_start)
        {
            // 第一部分：仅t1
            auto it = std::upper_bound(cum_t1_all.begin(), cum_t1_all.end(), p_i);
            int idx = std::distance(cum_t1_all.begin(), it) - 1;

            X_t.pos.push_back(X_1.pos[idx]);
            Y_t.pos.push_back(Y_1.pos[idx]);
            X_t.vel.push_back(X_1.vel[idx]);
            Y_t.vel.push_back(Y_1.vel[idx]);
            X_t.acc.push_back(X_1.acc[idx]);
            Y_t.acc.push_back(Y_1.acc[idx]);
            X_t.jerk.push_back(X_1.jerk[idx]);
            Y_t.jerk.push_back(Y_1.jerk[idx]);
            X_t.snap.push_back(X_1.snap[idx]);
            Y_t.snap.push_back(Y_1.snap[idx]);
        }
        else if (p_i >= overlap_end)
        {
            // 第三部分：仅t2
            int t2_time = p_i - overlap_end + t_tran;
            auto it = std::upper_bound(cum_t2_all.begin(), cum_t2_all.end(), t2_time);
            int idx = std::distance(cum_t2_all.begin(), it) - 1;

            // 检查是否需要插值计算(初值不对应t2原先边界点)
            if (std::find(cum_t2_all.begin(), cum_t2_all.end(), t2_time) == cum_t2_all.end())
            {
                double t_cal = (t2_time - cum_t2_all[idx]) * T;
                auto [X_cal_s, X_cal_j, X_cal_a, X_cal_v, X_cal_p] = Combine_polyCalc(idx, X_2, t_cal);
                X_t.pos.push_back(X_cal_p);
                X_t.vel.push_back(X_cal_v);
                X_t.acc.push_back(X_cal_a);
                X_t.jerk.push_back(X_cal_j);
                X_t.snap.push_back(X_cal_s);
                auto [Y_cal_s, Y_cal_j, Y_cal_a, Y_cal_v, Y_cal_p] = Combine_polyCalc(idx, Y_2, t_cal);
                Y_t.pos.push_back(Y_cal_p);
                Y_t.vel.push_back(Y_cal_v);
                Y_t.acc.push_back(Y_cal_a);
                Y_t.jerk.push_back(Y_cal_j);
                Y_t.snap.push_back(Y_cal_s);
            }
            else
            {
                X_t.pos.push_back(X_2.pos[idx]);
                Y_t.pos.push_back(Y_2.pos[idx]);
                X_t.vel.push_back(X_2.vel[idx]);
                Y_t.vel.push_back(Y_2.vel[idx]);
                X_t.acc.push_back(X_2.acc[idx]);
                Y_t.acc.push_back(Y_2.acc[idx]);
                X_t.jerk.push_back(X_2.jerk[idx]);
                Y_t.jerk.push_back(Y_2.jerk[idx]);
                X_t.snap.push_back(X_2.snap[idx]);
                Y_t.snap.push_back(Y_2.snap[idx]);
            }
        }
        else
        {
            // 重叠部分：t1和t2相加
            auto it1 = std::upper_bound(cum_t1_all.begin(), cum_t1_all.end(), p_i);
            int idx1 = std::distance(cum_t1_all.begin(), it1) - 1;

            int t2_time = p_i - overlap_start;
            auto it2 = std::upper_bound(cum_t2_all.begin(), cum_t2_all.end(), t2_time);
            int idx2 = std::distance(cum_t2_all.begin(), it2) - 1;

            if (std::find(cum_t1_all.begin(), cum_t1_all.end(), p_i) == cum_t1_all.end())
            {
                // 情况1: p_i不在cum_t1_all中，需要对t1进行插值计算
                double t_cal = (p_i - cum_t1_all[idx1]) * T;
                auto [X_cal_s, X_cal_j, X_cal_a, X_cal_v, X_cal_p] = Combine_polyCalc(idx1, X_1, t_cal);
                auto [Y_cal_s, Y_cal_j, Y_cal_a, Y_cal_v, Y_cal_p] = Combine_polyCalc(idx1, Y_1, t_cal);

                // 位置合并：插值结果 + X_2位置 - X_2初始位置偏移
                std::vector<double> pos_x = X_cal_p;
                std::vector<double> pos_y = Y_cal_p;

                // 确保向量大小一致，取较小的尺寸
                size_t min_size = std::min({pos_x.size(), pos_y.size(),
                                            X_2.pos[idx2].size(), Y_2.pos[idx2].size()});

                for (size_t k = 0; k < min_size; k++)
                {
                    if (k == 0)
                    {
                        // 位置项需要减去X_2的初始位置偏移
                        pos_x[k] += X_2.pos[idx2][k] - X_2.pos[0][0];
                        pos_y[k] += Y_2.pos[idx2][k] - Y_2.pos[0][0];
                    }
                    else
                    {
                        // 高阶项直接相加
                        pos_x[k] += X_2.pos[idx2][k];
                        pos_y[k] += Y_2.pos[idx2][k];
                    }
                }

                // 速度、加速度、加加速度直接相加
                std::vector<double> vel_x = X_cal_v;
                std::vector<double> vel_y = Y_cal_v;
                min_size = std::min({vel_x.size(), vel_y.size(),
                                     X_2.vel[idx2].size(), Y_2.vel[idx2].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    vel_x[k] += X_2.vel[idx2][k];
                    vel_y[k] += Y_2.vel[idx2][k];
                }

                std::vector<double> acc_x = X_cal_a;
                std::vector<double> acc_y = Y_cal_a;
                min_size = std::min({acc_x.size(), acc_y.size(),
                                     X_2.acc[idx2].size(), Y_2.acc[idx2].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    acc_x[k] += X_2.acc[idx2][k];
                    acc_y[k] += Y_2.acc[idx2][k];
                }

                std::vector<double> jerk_x = X_cal_j;
                std::vector<double> jerk_y = Y_cal_j;
                min_size = std::min({jerk_x.size(), jerk_y.size(),
                                     X_2.jerk[idx2].size(), Y_2.jerk[idx2].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    jerk_x[k] += X_2.jerk[idx2][k];
                    jerk_y[k] += Y_2.jerk[idx2][k];
                }

                // 存储结果
                X_t.pos.push_back(pos_x);
                Y_t.pos.push_back(pos_y);
                X_t.vel.push_back(vel_x);
                Y_t.vel.push_back(vel_y);
                X_t.acc.push_back(acc_x);
                Y_t.acc.push_back(acc_y);
                X_t.jerk.push_back(jerk_x);
                Y_t.jerk.push_back(jerk_y);
                X_t.snap.push_back(X_cal_s + X_2.snap[idx2]);
                Y_t.snap.push_back(Y_cal_s + Y_2.snap[idx2]);
            }
            else if (std::find(cum_t2_all.begin(), cum_t2_all.end(), t2_time) == cum_t2_all.end())
            {
                // 情况2: t2_time不在cum_t2_all中，需要对t2进行插值计算
                double t_cal = (t2_time - cum_t2_all[idx2]) * T;
                auto [X_cal_s, X_cal_j, X_cal_a, X_cal_v, X_cal_p] = Combine_polyCalc(idx2, X_2, t_cal);
                auto [Y_cal_s, Y_cal_j, Y_cal_a, Y_cal_v, Y_cal_p] = Combine_polyCalc(idx2, Y_2, t_cal);

                // 位置合并：插值结果 + X_1位置 - X_2初始位置偏移
                std::vector<double> pos_x = X_cal_p;
                std::vector<double> pos_y = Y_cal_p;

                size_t min_size = std::min({pos_x.size(), pos_y.size(),
                                            X_1.pos[idx1].size(), Y_1.pos[idx1].size()});

                for (size_t k = 0; k < min_size; k++)
                {
                    if (k == 0)
                    {
                        // 位置项需要减去X_2的初始位置偏移
                        pos_x[k] += X_1.pos[idx1][k] - X_2.pos[0][0];
                        pos_y[k] += Y_1.pos[idx1][k] - Y_2.pos[0][0];
                    }
                    else
                    {
                        // 高阶项直接相加
                        pos_x[k] += X_1.pos[idx1][k];
                        pos_y[k] += Y_1.pos[idx1][k];
                    }
                }

                // 速度、加速度、加加速度直接相加
                std::vector<double> vel_x = X_cal_v;
                std::vector<double> vel_y = Y_cal_v;
                min_size = std::min({vel_x.size(), vel_y.size(),
                                     X_1.vel[idx1].size(), Y_1.vel[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    vel_x[k] += X_1.vel[idx1][k];
                    vel_y[k] += Y_1.vel[idx1][k];
                }

                std::vector<double> acc_x = X_cal_a;
                std::vector<double> acc_y = Y_cal_a;
                min_size = std::min({acc_x.size(), acc_y.size(),
                                     X_1.acc[idx1].size(), Y_1.acc[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    acc_x[k] += X_1.acc[idx1][k];
                    acc_y[k] += Y_1.acc[idx1][k];
                }

                std::vector<double> jerk_x = X_cal_j;
                std::vector<double> jerk_y = Y_cal_j;
                min_size = std::min({jerk_x.size(), jerk_y.size(),
                                     X_1.jerk[idx1].size(), Y_1.jerk[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    jerk_x[k] += X_1.jerk[idx1][k];
                    jerk_y[k] += Y_1.jerk[idx1][k];
                }

                // 存储结果
                X_t.pos.push_back(pos_x);
                Y_t.pos.push_back(pos_y);
                X_t.vel.push_back(vel_x);
                Y_t.vel.push_back(vel_y);
                X_t.acc.push_back(acc_x);
                Y_t.acc.push_back(acc_y);
                X_t.jerk.push_back(jerk_x);
                Y_t.jerk.push_back(jerk_y);
                X_t.snap.push_back(X_cal_s + X_1.snap[idx1]);
                Y_t.snap.push_back(Y_cal_s + Y_1.snap[idx1]);
            }
            else if (std::find(cum_t2_all.begin(), cum_t2_all.end(), t2_time) != cum_t2_all.end() &&
                     std::find(cum_t1_all.begin(), cum_t1_all.end(), p_i) != cum_t1_all.end())
            {
                // 情况3: 两个时间点都在对应的累积时间数组中，无需插值直接相加
                // 位置合并：X_2位置 + X_1位置 - X_2初始位置偏移
                std::vector<double> pos_x = X_2.pos[idx2];
                std::vector<double> pos_y = Y_2.pos[idx2];

                size_t min_size = std::min({pos_x.size(), pos_y.size(), X_1.pos[idx1].size(), Y_1.pos[idx1].size()});

                for (size_t k = 0; k < min_size; k++)
                {
                    if (k == 0)
                    {
                        // 位置项需要减去X_2的初始位置偏移
                        pos_x[k] += X_1.pos[idx1][k] - X_2.pos[0][0];
                        pos_y[k] += Y_1.pos[idx1][k] - Y_2.pos[0][0];
                    }
                    else
                    {
                        // 高阶项直接相加
                        pos_x[k] += X_1.pos[idx1][k];
                        pos_y[k] += Y_1.pos[idx1][k];
                    }
                }

                // 速度、加速度、加加速度直接相加
                std::vector<double> vel_x = X_2.vel[idx2];
                std::vector<double> vel_y = Y_2.vel[idx2];
                min_size = std::min({vel_x.size(), vel_y.size(),
                                     X_1.vel[idx1].size(), Y_1.vel[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    vel_x[k] += X_1.vel[idx1][k];
                    vel_y[k] += Y_1.vel[idx1][k];
                }

                std::vector<double> acc_x = X_2.acc[idx2];
                std::vector<double> acc_y = Y_2.acc[idx2];
                min_size = std::min({acc_x.size(), acc_y.size(),
                                     X_1.acc[idx1].size(), Y_1.acc[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    acc_x[k] += X_1.acc[idx1][k];
                    acc_y[k] += Y_1.acc[idx1][k];
                }

                std::vector<double> jerk_x = X_2.jerk[idx2];
                std::vector<double> jerk_y = Y_2.jerk[idx2];
                min_size = std::min({jerk_x.size(), jerk_y.size(),
                                     X_1.jerk[idx1].size(), Y_1.jerk[idx1].size()});
                for (size_t k = 0; k < min_size; k++)
                {
                    jerk_x[k] += X_1.jerk[idx1][k];
                    jerk_y[k] += Y_1.jerk[idx1][k];
                }

                // 存储结果
                X_t.pos.push_back(pos_x);
                Y_t.pos.push_back(pos_y);
                X_t.vel.push_back(vel_x);
                Y_t.vel.push_back(vel_y);
                X_t.acc.push_back(acc_x);
                Y_t.acc.push_back(acc_y);
                X_t.jerk.push_back(jerk_x);
                Y_t.jerk.push_back(jerk_y);
                X_t.snap.push_back(X_2.snap[idx2] + X_1.snap[idx1]);
                Y_t.snap.push_back(Y_2.snap[idx2] + Y_1.snap[idx1]);
            }
        }
    }

    return std::make_tuple(t_combined, X_t, Y_t);
}

// 插补点生成
void ContinuousTrajectoryPlanner::generateTrajectoryValues(const std::vector<double> &t_segments_t,
                                                           const TrajectoryData &X_t, const TrajectoryData &Y_t)
{
    // 计算总时间
    double total_time = std::accumulate(t_segments_t.begin(), t_segments_t.end(), 0.0);

    // 创建时间序列
    std::vector<double> t_total;
    for (double t = 0; t <= total_time; t += T)
    {
        t_total.push_back(t);
    }

    // 初始化轨迹值向量
    std::vector<double> pos_vals_x(t_total.size(), 0);
    std::vector<double> pos_vals_y(t_total.size(), 0);
    std::vector<double> vel_vals_x(t_total.size(), 0);
    std::vector<double> vel_vals_y(t_total.size(), 0);
    std::vector<double> acc_vals_x(t_total.size(), 0);
    std::vector<double> acc_vals_y(t_total.size(), 0);
    std::vector<double> jerk_vals_x(t_total.size(), 0);
    std::vector<double> jerk_vals_y(t_total.size(), 0);
    std::vector<double> snap_vals_x(t_total.size(), 0);
    std::vector<double> snap_vals_y(t_total.size(), 0);

    // 计算累积时间段
    std::vector<double> t_segments_sum = {0};
    for (double seg_time : t_segments_t)
    {
        t_segments_sum.push_back(t_segments_sum.back() + seg_time);
    }

    // 填充轨迹值
    double current_time = 0;
    int segment_idx = 0;

    for (size_t k = 0; k < t_segments_t.size(); k++)
    {
        double seg_duration = t_segments_t[k];

        if (seg_duration <= 0)
            continue;

        double t_start = current_time;
        double t_end = current_time + seg_duration;

        // 找到当前时间段对应的索引
        for (size_t i = 0; i < t_total.size(); i++)
        {
            if (t_total[i] >= t_start && t_total[i] <= t_end)
            {
                double t_local = t_total[i] - t_start;

                pos_vals_x[i] = polyval(flip(X_t.pos[segment_idx]), t_local);
                pos_vals_y[i] = polyval(flip(Y_t.pos[segment_idx]), t_local);
                vel_vals_x[i] = polyval(flip(X_t.vel[segment_idx]), t_local);
                vel_vals_y[i] = polyval(flip(Y_t.vel[segment_idx]), t_local);
                acc_vals_x[i] = polyval(flip(X_t.acc[segment_idx]), t_local);
                acc_vals_y[i] = polyval(flip(Y_t.acc[segment_idx]), t_local);
                jerk_vals_x[i] = polyval(flip(X_t.jerk[segment_idx]), t_local);
                jerk_vals_y[i] = polyval(flip(Y_t.jerk[segment_idx]), t_local);
                snap_vals_x[i] = X_t.snap[segment_idx];
                snap_vals_y[i] = Y_t.snap[segment_idx];
            }
        }

        current_time = t_end;
        segment_idx++;
    }

    // 输出结果
    std::cout << "总时间=" << total_time << " s" << std::endl;
}