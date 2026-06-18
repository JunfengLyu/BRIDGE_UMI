#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <chrono>

// 包含设计的五个核心模块头文件
#include "UMITypes.h"
#include "BayesEstimator.h"
#include "HashEngine.h"
#include "BandedDP.h"
#include "GraphCollapse.h"

using namespace std;

// 从 TSV 读取初始 UMI 数据
vector<UMINode> read_umis_from_tsv(const string& filename) {
    vector<UMINode> nodes;
    ifstream infile(filename);
    if (!infile.is_open()) {
        cerr << "Error: Cannot open input file " << filename << endl;
        return nodes;
    }

    string line, seq, qual;
    int count;
    // 跳过表头
    getline(infile, line);
    while (getline(infile, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        if (iss >> seq >> count >> qual) {
            UMINode node;
            node.sequence = seq;
            node.initial_count = count;
            node.quality = qual;
            node.final_count = 0; // 坍缩前初始为 0
            node.parent_index = -1; // -1 表示指向自己
            nodes.push_back(node);
        }
    }
    return nodes;
}
// 将结果写出到 TSV
void write_roots_to_tsv(const string& filename, const vector<UMINode>& nodes) {
    ofstream outfile(filename);
    if (!outfile.is_open()) {
        cerr << "Error: Cannot open output file " << filename << endl;
        return;
    }
    outfile << "Original_UMI\tCorrected_Count\n";

    for (int i = 0; i < nodes.size(); ++i) {
        // 只有独立成根（指向自己），且丰度大于 0 的节点才输出
        if (nodes[i].final_count > 0 && nodes[i].parent_index == i) {
            outfile << nodes[i].sequence << "\t" << nodes[i].final_count << "\n";
        }
    }
}
// 主调度程序 (Pipeline)
int main() {
    auto start_time = chrono::high_resolution_clock::now();
    cout << "[INFO] Starting BRIDGE-UMI Pipeline..." << endl;

    // 0. 参数配置
    const string input_file = "input_umis.tsv";
    const string output_file = "collapsed_roots.tsv";
    int L = 0;                // UMI 长度 (读取时动态获取)
    int K = 6;               // Hash 核心区窗口长度
    float theta_q = 20.0f;    // 质量截断阈值
    int w = 2;                // Banded DP 的带宽
    float alpha = 10.0f;       // 相对亲和力的丰度耦合因子

    // 1. 读取数据
    vector<UMINode> all_umis = read_umis_from_tsv(input_file);
    if (all_umis.empty()) return -1;
    L = all_umis[0].sequence.length();
    cout << "[INFO] Loaded " << all_umis.size() << " unique UMIs (Length: " << L << ")" << endl;

    // 为了分配内部 ID 并方便后续 DSU 操作，我们确保每个节点初始化其父指针
    for (int i = 0; i < all_umis.size(); ++i) {
        all_umis[i].parent_index = i; // 初始状态：每个人都是自己的 Root
    }

    // 2. 小批次 Bayes 估计端距离依赖罚分 (算法 2)
    cout << "[INFO] Phase 1: Running Bayes parameter estimation..." << endl;
    BayesEstimator bayes_estimator(L, 20, w);
    bayes_estimator.estimate_penalties(all_umis);

    // 3. 构建 Hash 引擎与 DP 算子，注入预计算表 (LUT)
    cout << "[INFO] Phase 2: Building Hardware-affinity LUTs and Inverted Index..." << endl;

    // 4.实例化 Hash 引擎。
    // 构造函数内部已经自动完成了 build_penalty_lut()，无需额外代码，之前的 TODO 直接删除。
    HashEngine hash_engine(K, theta_q);

    // 5.实例化 BandedDP 算子，并将上一步 Bayes 算好的惩罚矩阵直接注入！
    BandedDP banded_dp(w);
    // 从 Bayes 模块取出惩罚矩阵并注入 DP 算子！
    banded_dp.set_weight_lut(bayes_estimator.export_penalty_matrix());
    // 划分高频组 (H) 与低频组 (L) 的索引
    int M = all_umis.size();
    vector<int> high_freq_indices;
    vector<int> low_freq_indices;

    for (int i = 0; i < M; ++i) {
        high_freq_indices.push_back(i);
        low_freq_indices.push_back(i);
    }
    // Hash 引擎搜寻高频候选并返回候选池：Key 是低频节点索引，Value 是候选三元组 (高频索引, 偏移量)
    // 对应 Algorithm 3: Phase 2 Hash Search
    auto candidate_pools = hash_engine.search_candidates(all_umis, high_freq_indices, low_freq_indices);

    // 6. DAG 构建与拓扑决断 (算法 4: Phase 3.1 & 3.2)
    cout << "[INFO] Phase 3: DP Offset Alignment and DAG Construction..." << endl;
    for (int u_idx : low_freq_indices) {
        float min_F = 1e9;   // +infty
        int v_star_idx = -1; // null

        UMINode& u_node = all_umis[u_idx];

        // 遍历哈希碰撞召回的候选池
        if (candidate_pools.find(u_idx) != candidate_pools.end()) {
            for (const auto& candidate : candidate_pools[u_idx]) {
                int v_idx = candidate.target_idx;
                int delta = candidate.offset;
                UMINode& v_node = all_umis[v_idx];

                // 1. Offset-guided dynamic weighted edit distance
                float d = banded_dp.calculate_distance(u_node.sequence, v_node.sequence, delta);

                // 2. Calculate Relative Affinity Index
                float F = d - alpha * log10(v_node.initial_count > 0 ? v_node.initial_count : 1);

                if (F < min_F) {
                    min_F = F;
                    v_star_idx = v_idx;
                }
            }
        }

        // Apply One-way Connection Axiom to prevent chaining
        if (v_star_idx != -1) {
            UMINode& v_star_node = all_umis[v_star_idx];
            bool condition1 = (u_node.initial_count < v_star_node.initial_count);
            bool condition2 = (u_node.initial_count == v_star_node.initial_count && u_node.sequence > v_star_node.sequence);

            if (condition1 || condition2) {
                u_node.parent_index = v_star_idx; // 建立有向边 P[u] <- v*
            }
        }
    }

    // 7. DSU 拓扑坍缩与转录本溯源 (算法 4: Phase 3.3)
    cout << "[INFO] Phase 4: DSU Topological Collapse..." << endl;
    GraphCollapse::collapse_network(all_umis);

    // 8. 写出高质量净数据
    write_roots_to_tsv(output_file, all_umis);

    auto end_time = chrono::high_resolution_clock::now();
    chrono::duration<double> elapsed = end_time - start_time;
    cout << "[INFO] Pipeline completed successfully in " << elapsed.count() << " seconds." << endl;
    cout << "[INFO] Results saved to " << output_file << endl;

    return 0;
}