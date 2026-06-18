#include "BayesEstimator.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <iostream>

using namespace std;
namespace {

    constexpr double kInf = numeric_limits<double>::infinity();

    enum class Event : unsigned char { Match, Sub, Ins, Del };

    struct AlignedEvent {
        Event event;
        int pos;  // 0-based coordinate
    };

    struct AlignmentResult {
        vector<AlignedEvent> path;
        double log_likelihood = -kInf;
    };

    int end_distance(int pos, int L) {
        return min(pos, L - 1 - pos);
    }

    // 对数加法防下溢 (Log-sum-exp trick)
    double log_add(double a, double b) {
        if (a == -kInf) return b;
        if (b == -kInf) return a;
        if (a < b) swap(a, b);
        return a + log1p(exp(b - a));
    }

    // 后验概率 Gamma 计算
    double posterior_gamma(double log_alpha, double pi, int L) {
        pi = clamp(pi, 1e-12, 1.0 - 1e-12);
        const double log_beta = -static_cast<double>(L) * log(4.0);
        const double a = log(pi) + log_alpha;
        const double b = log1p(-pi) + log_beta;
        return exp(a - log_add(a, b));
    }

    // 带状 DP 先验路径推断
    AlignmentResult banded_align_prior(
        const string& high,
        const string& low,
        int band_width,
        double theta_sub,
        double theta_ins,
        double theta_del) {

        const int L = static_cast<int>(high.size());
        const double p_match = 1.0 - theta_sub - theta_ins - theta_del;

        const double c_sub = -log(theta_sub);
        const double c_ins = -log(theta_ins);
        const double c_del = -log(theta_del);
        const double log_match = log(p_match);
        const double log_sub = log(theta_sub);
        const double log_ins = log(theta_ins);
        const double log_del = log(theta_del);

        const int W = L + 1;

        // 使用 thread_local 避免紧凑循环中的高频 new/delete 堆内存分配
        thread_local vector<double> dp;
        thread_local vector<unsigned char> parent;

        if (dp.size() < static_cast<size_t>(W * W)) {
            dp.resize(W * W);
            parent.resize(W * W);
        }

        // 初始化内存
        fill(dp.begin(), dp.begin() + W * W, kInf);
        fill(parent.begin(), parent.begin() + W * W, 255);

        auto id = [W](int i, int j) { return i * W + j; };

        dp[id(0, 0)] = 0.0;
        parent[id(0, 0)] = 0;

        for (int i = 0; i <= L; ++i) {
            const int lo = max(0, i - band_width);
            const int hi = min(L, i + band_width);
            for (int j = lo; j <= hi; ++j) {
                const int cur = id(i, j);
                if (dp[cur] == kInf) continue;

                // 1. 匹配/替换 (Match / Sub)
                if (i < L && j < L && abs((i + 1) - (j + 1)) <= band_width) {
                    const bool same = (low[i] == high[j]);
                    const double add = same ? 0.0 : c_sub;
                    const int nxt = id(i + 1, j + 1);
                    if (dp[cur] + add < dp[nxt]) {
                        dp[nxt] = dp[cur] + add;
                        parent[nxt] = same ? static_cast<unsigned char>(Event::Match)
                            : static_cast<unsigned char>(Event::Sub);
                    }
                }

                // 2. 插入 (Insertion): i 前进，j 不动 => low 有额外字符
                if (i < L && abs((i + 1) - j) <= band_width) {
                    const int nxt = id(i + 1, j);
                    if (dp[cur] + c_ins < dp[nxt]) {
                        dp[nxt] = dp[cur] + c_ins;
                        parent[nxt] = static_cast<unsigned char>(Event::Ins);
                    }
                }

                // 3. 缺失 (Deletion): j 前进，i 不动 => high 有额外字符 (low 丢失)
                if (j < L && abs(i - (j + 1)) <= band_width) {
                    const int nxt = id(i, j + 1);
                    if (dp[cur] + c_del < dp[nxt]) {
                        dp[nxt] = dp[cur] + c_del;
                        parent[nxt] = static_cast<unsigned char>(Event::Del);
                    }
                }
            }
        }

        if (dp[id(L, L)] == kInf) return {};

        vector<AlignedEvent> rev_path;
        rev_path.reserve(static_cast<size_t>(L + band_width));
        double log_likelihood = 0.0;

        int i = L, j = L;
        while (i > 0 || j > 0) {
            const auto ev = static_cast<Event>(parent[id(i, j)]);
            switch (ev) {
            case Event::Match:
                --i; --j;
                rev_path.push_back({ Event::Match, i });
                log_likelihood += log_match;
                break;
            case Event::Sub:
                --i; --j;
                rev_path.push_back({ Event::Sub, i });
                log_likelihood += log_sub;
                break;
            case Event::Ins:
                --i; // Insertion in low -> decrement i
                rev_path.push_back({ Event::Ins, i });
                log_likelihood += log_ins;
                break;
            case Event::Del:
                --j; // Deletion from low -> decrement j
                rev_path.push_back({ Event::Del, j });
                log_likelihood += log_del;
                break;
            }
        }

        reverse(rev_path.begin(), rev_path.end());
        return { std::move(rev_path), log_likelihood };
    }

} // end anonymous namespace

// BayesEstimator 类方法实现

BayesEstimator::BayesEstimator(int length, int t_assign, int width)
    : L(length), T(t_assign), w_prior(width), epsilon(1e-4),
    r_sub(199.0), r_ins(499.0), r_del(499.0) {
    // 预分配惩罚矩阵内存: [3 种错误][(L+1)/2 个端距离 bin]
    int bins = (L + 1) / 2;
    penalty_matrix.assign(3, vector<double>(bins, 0.0));
}

void BayesEstimator::estimate_penalties(const vector<UMINode>& all_umis) {
    if (all_umis.empty()) return;
    int M = static_cast<int>(all_umis.size());
    int H = static_cast<int>(ceil(sqrt(static_cast<double>(M))));
    int bins = (L + 1) / 2;

    // 对序列按照频次进行间接排序，获取高低频索引
    vector<int> sorted_ids(M);
    iota(sorted_ids.begin(), sorted_ids.end(), 0);
    sort(sorted_ids.begin(), sorted_ids.end(), [&](int a, int b) {
        if (all_umis[a].initial_count != all_umis[b].initial_count)
            return all_umis[a].initial_count > all_umis[b].initial_count;
        return all_umis[a].sequence < all_umis[b].sequence;
        });

    vector<int> low_ids;
    low_ids.reserve(M);
    for (int i = H; i < M; ++i) {
        if (all_umis[sorted_ids[i]].initial_count <= 2) {
            low_ids.push_back(sorted_ids[i]);
        }
    }

    vector<double> n_sub(bins, 0.0), n_ins(bins, 0.0), n_del(bins, 0.0), total(bins, 0.0);

    const double theta_sub0 = 1.0 / (1.0 + r_sub);
    const double theta_ins0 = 1.0 / (1.0 + r_ins);
    const double theta_del0 = 1.0 / (1.0 + r_del);

    if (!low_ids.empty()) {
        for (int h = 0; h < H; ++h) {
            const auto& high_node = all_umis[sorted_ids[h]];

            for (int t = 0; t < T; ++t) {
                // 循环提取 T 个低频节点进行配对
                const int low_idx = low_ids[(static_cast<size_t>(h) * T + t) % low_ids.size()];
                const auto& low_node = all_umis[low_idx];

                const auto aln = banded_align_prior(
                    high_node.sequence, low_node.sequence, w_prior, theta_sub0, theta_ins0, theta_del0);

                if (aln.path.empty()) continue;

                // 计算弱先验 pi 与后验 gamma
                const double pi = static_cast<double>(high_node.initial_count) /
                    static_cast<double>(high_node.initial_count + low_node.initial_count);
                const double gamma = posterior_gamma(aln.log_likelihood, pi, L);

                // 按照发生位置的端距离加权累加事件频数
                for (const auto& item : aln.path) {
                    const int d = end_distance(item.pos, L);
                    total[d] += gamma;
                    if (item.event == Event::Sub) {
                        n_sub[d] += gamma;
                    }
                    else if (item.event == Event::Ins) {
                        n_ins[d] += gamma;
                    }
                    else if (item.event == Event::Del) {
                        n_del[d] += gamma;
                    }
                }
            }
        }
    }

    // 计算最终的后验惩罚并写入 penalty_matrix
    for (int d = 0; d < bins; ++d) {
        const double th_sub = (1.0 + n_sub[d]) / (1.0 + r_sub + total[d]);
        const double th_ins = (1.0 + n_ins[d]) / (1.0 + r_ins + total[d]);
        const double th_del = (1.0 + n_del[d]) / (1.0 + r_del + total[d]);

        // 存储至矩阵，对应 ErrorType: SUB=0, INS=1, DEL=2
        penalty_matrix[SUB][d] = -log(max(epsilon, th_sub));
        penalty_matrix[INS][d] = -log(max(epsilon, th_ins));
        penalty_matrix[DEL][d] = -log(max(epsilon, th_del));
    }
}

// 获取接口 (供其他模块查表)
double BayesEstimator::get_penalty(ErrorType type, int end_distance) const {
    if (end_distance >= penalty_matrix[type].size()) {
        end_distance = penalty_matrix[type].size() - 1;
    }
    return penalty_matrix[type][end_distance];
}

std::vector<std::vector<double>> BayesEstimator::export_penalty_matrix() const {
    return penalty_matrix;
}