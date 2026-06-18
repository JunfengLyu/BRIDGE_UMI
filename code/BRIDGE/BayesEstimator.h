#pragma once
#include "UMITypes.h"
#include <vector>
#include <cmath>

// 定义三种错误类型的枚举，方便代码可读性
enum ErrorType { SUB = 0, INS = 1, DEL = 2 };

class BayesEstimator {
private:
    int L;               // UMI 序列长度
    int T;               // 每个高频分配的低频序列数
    int w_prior;         // 先验 DP 的带宽
    double epsilon;      // 截断值 1e-4

    // 先验参数 r
    double r_sub, r_ins, r_del;

    // 存储最终计算出的端距离依赖惩罚：C_e(d)
    // 维度：[3][L/2 + 1] -> [错误类型][端距离]
    std::vector<std::vector<double>> penalty_matrix;

public:
    // 构造函数，初始化先验参数
    BayesEstimator(int length, int t_assign = 20, int width = 2);

    // 核心执行函数：输入全体 UMI，执行小批次采样与后验推断
    void estimate_penalties(const std::vector<UMINode>& all_umis);

    // 供下游模块（如 HashEngine 和 BandedDP）获取具体惩罚值的接口
    double get_penalty(ErrorType type, int end_distance) const;

    // 导出完整的 LUT 表，用于底层加速
    std::vector<std::vector<double>> export_penalty_matrix() const;
};