#pragma once
#include "UMITypes.h"
#include <vector>

class GraphCollapse {
public:
    // 路径压缩 Find 函数
    static int find_root(std::vector<UMINode>& nodes, int i);

    // 执行坍缩并聚合 Counts
    static void collapse_network(std::vector<UMINode>& nodes);
};
