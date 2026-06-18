#include "BandedDP.h"
#include <cmath>
#include <algorithm>
#include <iostream>

using namespace std;

// 枚举类型的对齐 0: SUB, 1: INS, 2: DEL
constexpr int TYPE_SUB = 0;
constexpr int TYPE_INS = 1;
constexpr int TYPE_DEL = 2;

// 构造函数
BandedDP::BandedDP(int w) : bandwidth(w) {
    // weight_lut 会在 main 中被设值
}

// 接收 Bayes 模块传来的 LUT
void BandedDP::set_weight_lut(const vector<vector<double>>& penalty_matrix) {
    // 将 double 降级为 float
    weight_lut.resize(penalty_matrix.size());
    for (size_t i = 0; i < penalty_matrix.size(); ++i) {
        weight_lut[i].resize(penalty_matrix[i].size());
        for (size_t j = 0; j < penalty_matrix[i].size(); ++j) {
            weight_lut[i][j] = static_cast<float>(penalty_matrix[i][j]);
        }
    }
}

// 偏移感知的带状 DP 核心算子 (OffsetBandedDP)
float BandedDP::calculate_distance(const string& u, const string& v, int delta) {
    int L = u.length();
    // 如果测到的移码 Delta 比预设的 bandwidth 还大，强制把带宽撑开，确保路径能够合法地从 (0,0) 走到 (L,L)
    int eff_w = std::max(bandwidth, std::abs(delta));

    // 创建 (L+1) x (L+1) 的 DP 矩阵。
    const float INF = 1e9f;
    vector<vector<float>> D(L + 1, vector<float>(L + 1, INF));

    // 初始化起点
    D[0][0] = 0.0f;

    // DP 状态转移：i 指向 u 的前缀，j 指向 v 的前缀
    for (int i = 0; i <= L; ++i) {

        // 动态计算该行 j 的安全探索边界（钳制在偏移中心对角线 Delta 两侧）
        // 对应公式：| (i - j) - \Delta | <= w
        int j_start = std::max(0, i - delta - eff_w);
        int j_end = std::min(L, i - delta + eff_w);

        for (int j = j_start; j <= j_end; ++j) {

            // 跳过原点
            if (i == 0 && j == 0) continue;

            float current_min = INF;

            // 1. 替换或匹配 (Substitution / Match)
            if (i > 0 && j > 0) {
                int d_val = std::min(i - 1, L - i); // 计算 u 中碱基的端距离
                float cost_sub = (u[i - 1] == v[j - 1]) ? 0.0f : weight_lut[TYPE_SUB][d_val];
                current_min = std::min(current_min, D[i - 1][j - 1] + cost_sub);
            }

            // 2. 缺失 (Deletion from u)
            if (i > 0) {
                int d_val = std::min(i - 1, L - i);
                float cost_del = weight_lut[TYPE_DEL][d_val];
                current_min = std::min(current_min, D[i - 1][j] + cost_del);
            }

            // 3. 插入 (Insertion into u)
            if (j > 0) {
                int d_val = std::min(j - 1, L - j); // 对应公式中的 d(j)
                float cost_ins = weight_lut[TYPE_INS][d_val];
                current_min = std::min(current_min, D[i][j - 1] + cost_ins);
            }

            // 写入当前格
            D[i][j] = current_min;
        }
    }

    // 返回全局编辑代价
    return D[L][L];
}