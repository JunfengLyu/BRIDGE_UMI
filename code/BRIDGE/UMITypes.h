#pragma once
#include <string>
#include <vector>

struct UMINode {
    std::string sequence;
    int initial_count;
    std::string quality;      // Phred33 质量字符串
    int final_count = 0;      // 坍缩后的丰度
    int parent_index = -1;    // DSU 父节点指针
};

struct CandidateEdge {
    int target_idx;           // 高频父节点在数组中的索引
    int offset;               // 物理偏移量 Delta
    float affinity_score;     // 相对亲和力 F
};
