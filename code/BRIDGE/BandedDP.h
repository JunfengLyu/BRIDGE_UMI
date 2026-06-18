#pragma once
#include <string>
#include <vector>
#include <algorithm>

class BandedDP {
private:
    int bandwidth;
    // 预计算的二维浮点权重表 [d][Phred_q]
    std::vector<std::vector<float>> weight_lut;

public:
    BandedDP(int w);
    void initialize_weight_lut();
    void set_weight_lut(const std::vector<std::vector<double>>& penalty_matrix);
    // 偏移感知的带状 DP 计算
    float calculate_distance(const std::string& u, const std::string& v, int delta);
};
