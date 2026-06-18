#include "HashEngine.h"
#include <cmath>
#include <iostream>

using namespace std;

HashEngine::HashEngine(int k_size, float q_thresh)
    : K(k_size), quality_threshold(q_thresh) {
    build_penalty_lut();
}

// 预计算定长惩罚表 (Penalty LUT)
void HashEngine::build_penalty_lut() {
    penalty_lut.resize(41, 0.0f);
    for (int q = 0; q <= 40; ++q) {
        // Phred 质量分数转惩罚：质量越高，惩罚越趋近于 0
        // 将浮点运算锁定在初始化阶段，后续循环只需查表 O(1)
        penalty_lut[q] = static_cast<float>(pow(10.0, -q / 10.0) * 100.0);
    }
}

// 核心区 2-bit 密集压缩 (包含边界与 N 字符截断)
uint32_t HashEngine::encode_kmer(const string& seq, int start_idx) const {
    uint32_t feature = 0;
    for (int k = 0; k < K; ++k) {
        char base = seq[start_idx + k];
        uint32_t bits = 0;
        switch (base) {
        case 'A': bits = 0; break;
        case 'C': bits = 1; break;
        case 'G': bits = 2; break;
        case 'T': bits = 3; break;
        default:
            // 遇到 'N' 或其他非法字符，返回 uint32_t 的最大值作为失败标记
            return 0xFFFFFFFF;
        }
        // 利用位移 (<<) 和按位或 (|) 压入寄存器，速度极快
        feature |= (bits << (2 * k));
    }
    return feature;
}

// 动态质量感知、建立倒排索引并搜寻候选 (Phase 2)
unordered_map<int, vector<CandidateEdge>> HashEngine::search_candidates(
    const vector<UMINode>& all_umis,
    const vector<int>& high_freq_indices,
    const vector<int>& low_freq_indices) {

    // 步骤 A: 对高频组建立倒排索引字典
    // Key: 2-bit 特征; Value: vector of <UMI 物理索引, 起始偏移位置>
    unordered_map<uint32_t, vector<pair<int, int>>> index_map;
    int L = all_umis[0].sequence.length();

    for (int h_idx : high_freq_indices) {
        const string& seq = all_umis[h_idx].sequence;
        const string& qual = all_umis[h_idx].quality;

        for (int idx_H = 0; idx_H <= L - K; ++idx_H) {
            float q_penalty = 0.0f;
            for (int j = 0; j < K; ++j) {
                int q_val = qual[idx_H + j] - 33; // Phred33 解码
                if (q_val < 0) q_val = 0;
                if (q_val > 40) q_val = 40;
                q_penalty += penalty_lut[q_val];  // O(1) 查表累加
            }

            if (q_penalty < quality_threshold) {
                uint32_t feature = encode_kmer(seq, idx_H);
                if (feature != 0xFFFFFFFF) { // 成功避开了 'N'
                    index_map[feature].push_back({ h_idx, idx_H });
                }
            }
        }
    }

    // 步骤 B: 扫描低频组，发生哈希碰撞则提取候选父节点并计算宏观移码 Delta
    unordered_map<int, vector<CandidateEdge>> candidate_pools;

    for (int l_idx : low_freq_indices) {
        const string& seq = all_umis[l_idx].sequence;
        const string& qual = all_umis[l_idx].quality;

        // 使用布尔数组防止同一个高频父节点被同一个低频节点的多个不同锚点重复添加
        unordered_map<int, bool> already_added;

        for (int idx_L = 0; idx_L <= L - K; ++idx_L) {
            float q_penalty = 0.0f;
            for (int j = 0; j < K; ++j) {
                int q_val = qual[idx_L + j] - 33;
                if (q_val < 0) q_val = 0;
                if (q_val > 40) q_val = 40;
                q_penalty += penalty_lut[q_val];
            }

            if (q_penalty < quality_threshold) {
                uint32_t feature = encode_kmer(seq, idx_L);
                if (feature != 0xFFFFFFFF) {
                    // 查表：是否发生碰撞
                    auto it = index_map.find(feature);
                    if (it != index_map.end()) {
                        for (const auto& match : it->second) {
                            int target_idx = match.first;
                            int idx_H = match.second;

                            if (!already_added[target_idx]) {
                                int delta = idx_L - idx_H; // 计算宏观移码 (Formula: \Delta = idx_L - idx_H)

                                CandidateEdge edge;
                                edge.target_idx = target_idx;
                                edge.offset = delta;
                                edge.affinity_score = 0.0f; // 留给 Phase 3 计算

                                candidate_pools[l_idx].push_back(edge);
                                already_added[target_idx] = true;
                            }
                        }
                    }
                }
            }
        }
    }

    return candidate_pools;
}