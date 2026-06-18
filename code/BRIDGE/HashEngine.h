#pragma once
#include "UMITypes.h" 
#include <string>
#include <unordered_map>
#include <vector>
#include <cstdint>

class HashEngine {
private:
    int K;
    float quality_threshold;
    std::vector<float> penalty_lut;

    // 2-bit 编码器：包含防越界与 'N' 字符截断逻辑
    uint32_t encode_kmer(const std::string& seq, int start_idx) const;

public:
    HashEngine(int k_size, float q_thresh);
    void build_penalty_lut();
    std::unordered_map<int, std::vector<CandidateEdge>> search_candidates(
        const std::vector<UMINode>& all_umis,
        const std::vector<int>& high_freq_indices,
        const std::vector<int>& low_freq_indices);
};