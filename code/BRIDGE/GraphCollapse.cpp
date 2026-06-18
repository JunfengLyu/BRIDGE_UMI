#include "GraphCollapse.h"

// 递归溯源与路径压缩 (Path Compression)
int GraphCollapse::find_root(std::vector<UMINode>& nodes, int i) {
    if (nodes[i].parent_index != i) {
        // 递归寻找根节点，并直接将当前节点的指针连到根节点上
        nodes[i].parent_index = find_root(nodes, nodes[i].parent_index);
    }
    return nodes[i].parent_index;
}

// 拓扑坍缩与表达量聚合
void GraphCollapse::collapse_network(std::vector<UMINode>& nodes) {
    // 遍历所有节点 (无论是高频还是低频)
    for (int i = 0; i < nodes.size(); ++i) {
        int root_idx = find_root(nodes, i);

        // 将自身的初始计数累加到最源头的祖先节点中
        nodes[root_idx].final_count += nodes[i].initial_count;

        // 为了确保干净的数据流，如果当前节点不是根节点，清空其 final_count
        if (root_idx != i) {
            nodes[i].final_count = 0;
        }
    }
}