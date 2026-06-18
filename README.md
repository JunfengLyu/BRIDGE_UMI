# BRIDGE-UMI

**BRIDGE**（Bayesian-based Region-aware and Indel-tolerant Dynamic Graph Error-correction Framework for UMI Deduplication）是一个面向 UMI 去重与纠错的 C++/Python 项目。UMI 在 PCR 扩增和测序过程中会产生替换、插入和缺失错误，导致同一原始分子被拆分为多个观测 UMI；BRIDGE 通过位置异质性建模、插入缺失容忍比对和图坍缩，恢复更接近真实分子来源的 UMI 计数。

## 方法流程

![BRIDGE pipeline](figs/Pipeline.png)

BRIDGE 的整体流程由 Bayes 端距离罚分估计、质量感知 k-mer 候选召回、偏移引导的带状动态规划比对、相对亲和力决断和 DSU 图坍缩组成。输入为同一细胞 barcode 与基因上下文下的观测 UMI 序列、count 和质量字符串，输出为校正后的 root UMI 及其聚合 count。

## 方法子模块

### 1. Bayes 端距离依赖罚分估计

BRIDGE 首先从 unique UMI 中选取高丰度序列作为潜在真实 UMI，并用低丰度序列作为候选错误变体进行小批次配对。通过弱丰度先验和比对路径似然估计低频 UMI 来源于高频 UMI 的后验概率，再统计替换、插入和缺失事件在不同端距离上的加权频数，得到端距离依赖的错误率与惩罚函数。

### 2. 质量感知 k-mer 哈希候选召回

为了避免对所有 UMI 进行二次复杂度的两两比对，BRIDGE 使用滑动窗口提取高质量 k-mer 锚点，并将 A/C/G/T 以 2-bit 方式压缩为整数特征构建倒排索引。查询序列命中相同锚点时，系统记录候选父节点及锚点相对偏移量，为后续插入缺失容忍比对提供坐标先验。

### 3. 偏移引导的加权带状动态规划

对于候选 UMI 对，BRIDGE 在偏移对角线附近宽度为 `w` 的带状区域内计算加权编辑距离。替换、插入和缺失的惩罚由 Bayes 模块提供，并随端距离变化，因此末端噪声可被软化处理，而核心区差异会保留更强区分度。

### 4. 相对亲和力决断与 DAG 构建

BRIDGE 使用相对亲和力指数

```text
F(u, v) = d(u, v) - alpha * log10(count(v))
```

综合序列距离和候选父节点丰度，选择每个低丰度 UMI 的最佳父节点。同时通过“低丰度指向高丰度；丰度相同则字典序大者指向小者”的单向连接规则构建有向无环图，降低链式误合并风险。

### 5. DSU 拓扑坍缩与 count 聚合

在得到有向父节点关系后，BRIDGE 使用带路径压缩的并查集追溯 root UMI，并将所有子节点 count 聚合到 root 上。最终输出的 root UMI 可作为下游表达矩阵构建前的净化 UMI 计数。

## Benchmark 结果

Benchmark 使用 Calib 风格的公开模拟框架生成具有 ground truth 的 UMI 数据集，并比较 UMI-tools directional、UMICollapse directional 和 BRIDGE（Our works）三种方法。实验包含 400 个真实 root UMI，经 PCR 扩增和错误模拟后得到 13,326 条 reads 与 1,326 个 unique observed UMI。

![Benchmark metrics](figs/method_metric_bars.png)

评价采用 unique observed UMI 层面的 pairwise clustering 指标。对任意两个 observed UMI，若 ground truth 中同源且方法也分到同一簇，则为 TP；若 ground truth 中不同源但方法合并，则为 FP；若 ground truth 中同源但方法未合并，则为 FN；若二者均认为不同源，则为 TN。Accuracy 定义为 `(TP + TN) / (TP + FP + FN + TN)`，Recall 定义为 `TP / (TP + FN)`。

| 方法 | Accuracy | Recall | Precision |
|---|---:|---:|---:|
| UMI-tools directional | 0.999721 | 0.909627 | 1.000000 |
| UMICollapse directional | 0.999871 | 0.973810 | 0.984340 |
| Our works | 0.999975 | 0.991885 | 1.000000 |

由于 pairwise negative pairs 远多于 positive pairs，三种方法的 Accuracy 均较高；更有区分度的是 Recall。BRIDGE 在该 benchmark 上取得最高 Recall，说明其对真实同源错误 UMI 的归并能力更强。

## 复杂度分析

设总 reads 数为 `N_total`，去重后的 unique UMI 数为 `N`，UMI 长度为 `L`，带状 DP 带宽为 `w`，平均候选父节点数为 `E_avg`。

- Bayes 罚分估计：选取 `H = ceil(sqrt(N))` 个高丰度 UMI，每个分配固定数量 `T` 个低丰度配对，单次带状 DP 为 `O(Lw)`，整体约为 `O(sqrt(N) * T * Lw)`。
- k-mer 哈希候选召回：每条 UMI 扫描 `L-K+1` 个窗口，2-bit 编码和 LUT 查询为常数操作，整体为 `O(NL)`。
- 候选比对与图构建：对每个候选边执行偏移带状 DP，复杂度为 `O(N * E_avg * Lw)`；当 hash 锚点具有足够特异性时，`E_avg` 通常较小。
- DSU 图坍缩：带路径压缩并查集的摊还复杂度为 `O(N * alpha(N))`，其中 `alpha` 为反阿克曼函数，实践中近似常数。

综合来看，BRIDGE 避免了 `O(N^2)` 全量两两比对，主导项接近 `O(NLw)`；空间复杂度主要来自 UMI 数组、父节点数组和倒排索引，约为 `O(N + sqrt(N) * L)`。

## 代码目录说明

### `code/BRIDGE`

- `BRIDGE.slnx`：BRIDGE C++ 工程的 Visual Studio solution 文件。
- `BRIDGE/BRIDGE.vcxproj`：用于构建 BRIDGE 可执行程序的 Visual Studio C++ 工程配置文件。
- `BRIDGE/BRIDGE.vcxproj.filters`：Visual Studio 中源文件和头文件的分组元数据。
- `BRIDGE/BRIDGE.vcxproj.user`：Visual Studio 用户级工程设置文件。
- `BRIDGE/main.cpp`：主流程入口，负责读取 UMI、估计惩罚、召回候选、比对打分、图坍缩和结果输出。
- `BRIDGE/UMITypes.h`：定义 UMI 节点和候选边等共享数据结构。
- `BRIDGE/BayesEstimator.h`：声明端距离依赖错误惩罚的贝叶斯估计接口。
- `BRIDGE/BayesEstimator.cpp`：实现基于高低丰度 UMI 配对的后验错误惩罚估计。
- `BRIDGE/HashEngine.h`：声明质量感知 k-mer 哈希和候选召回接口。
- `BRIDGE/HashEngine.cpp`：实现 2-bit k-mer 编码、质量过滤、倒排索引构建和候选池生成。
- `BRIDGE/BandedDP.h`：声明偏移感知的加权带状动态规划接口。
- `BRIDGE/BandedDP.cpp`：使用 Bayes penalty lookup table 实现加权编辑距离比对。
- `BRIDGE/GraphCollapse.h`：声明基于并查集的根节点查找与丰度聚合接口。
- `BRIDGE/GraphCollapse.cpp`：实现路径压缩和最终 count 聚合到 root UMI。
- `BRIDGE/input_umis.tsv`：包含 UMI 序列、丰度和 Phred 质量字符串的小型示例输入表。
- `BRIDGE/collapsed_roots.tsv`：包含 root UMI 和校正后 count 的示例输出表。

### `code/Benchmark`

- `Benchmark/run_umi_benchmark.py`：可复现 benchmark 脚本，用于生成模拟 UMI 数据、运行对比方法并计算 pairwise 指标。
- `Benchmark/datasets/true_root_umis.fa`：作为真实分子来源的 ground-truth root UMI 序列。
- `Benchmark/datasets/amplified_umis.fa`：由 Calib 风格模拟器从 root UMI 扩增得到的 PCR 后 UMI 序列。
- `Benchmark/datasets/bridge_input.tsv`：按 unique observed UMI 聚合后的 BRIDGE 风格输入表。
- `Benchmark/datasets/read_level_truth.tsv`：将每条模拟 read 映射到真实 root UMI 的 read-level truth 表。
- `Benchmark/datasets/unique_umi_truth.tsv`：将每个 observed UMI 映射到 majority root cluster 的 unique-UMI truth 表。
- `Benchmark/datasets/position_mutation_probability.tsv`：根据 ground truth 统计得到的逐位置突变概率表。
- `Benchmark/datasets/official_calib_barcodes.txt`：由 Calib barcode 生成脚本产生的候选 UMI/条形码池。
- `Benchmark/datasets/benchmark_summary.tsv`：记录 benchmark 生成参数的数据集元信息表。
- `Benchmark/tools/calib/README.md`：保留的 Calib 原始说明文档，用于说明模拟脚本来源。
- `Benchmark/tools/calib/LICENSE`：Calib 脚本对应的许可证文件。
- `Benchmark/tools/calib/Makefile`：Calib 原始 Makefile，作为完整模拟流程的参考。
- `Benchmark/tools/calib/simulating/generate_barcodes.py`：Calib 中用于生成随机 UMI/条形码序列的辅助脚本。
- `Benchmark/tools/calib/simulating/pcr_duplication.py`：Calib 中用于 PCR duplication 和 substitution error 模拟的辅助脚本。
- `Benchmark/tools/umicollapse/README.md`：保留的 UMICollapse 原始说明文档，用于说明工具来源和命令参数。
- `Benchmark/tools/umicollapse/LICENSE`：UMICollapse 工具对应的许可证文件。
- `Benchmark/tools/umicollapse/Manifest.txt`：UMICollapse Java 可执行文件的 manifest 元数据。
- `Benchmark/tools/umicollapse/umicollapse.jar`：作为外部对比方法运行的 UMICollapse 可执行 jar。
- `Benchmark/tools/umicollapse/lib/htsjdk-2.19.0.jar`：UMICollapse 进行 FASTQ/SAM/BAM 解析所需的 Java 依赖。
- `Benchmark/tools/umicollapse/lib/snappy-java-1.1.7.3.jar`：UMICollapse 支持压缩数据时所需的 Java 依赖。
- `README`：概括说明 `BRIDGE` 与 `Benchmark` 下各文件或代码的功能。
- `REQUIREMENT`：说明运行 BRIDGE 主程序和 Benchmark 流程所需的工具与环境配置。

## 环境依赖

### BRIDGE C++ 主程序

- 操作系统：Windows、macOS 或 Linux。
- 编译器：支持 C++20 的 MSVC、`clang++` 或 `g++`。
- C++ 第三方库：无，仅依赖 C++ 标准库。

macOS/Linux 示例编译命令：

```bash
cd code/BRIDGE
clang++ -std=c++20 -O2 main.cpp BandedDP.cpp BayesEstimator.cpp GraphCollapse.cpp HashEngine.cpp -o bridge
./bridge
```

程序默认读取当前目录下的 `input_umis.tsv`，并输出 `collapsed_roots.tsv`。

### Benchmark 流程

- Python：Python 3.10 或更高版本。
- Python 包：`numpy`、`pandas`、`matplotlib`。
- Java：Java 11 或更高版本，用于运行 UMICollapse。
- 外部工具：Calib helper scripts 与 UMICollapse jar 已随 `code/Benchmark/tools` 一并整理。

推荐安装 Python 依赖：

```bash
python3 -m pip install numpy pandas matplotlib
```

运行 benchmark：

```bash
python3 code/Benchmark/run_umi_benchmark.py
```

默认结果输出到 `code/Benchmark/results`。
