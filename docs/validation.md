# 验证与实测

## 1. 百万面性能（可在本地复现）

平台：Windows x64，AMD Ryzen 7 H 255，系统报告物理内存 31.3 GiB；MSVC 19.52，CMake Release，CPU 单线程。每种尺寸独立启动一次进程，用默认参数保留 25% 面数。

测试网格为 $[0,1]^2$ 上的规则三角剖分，$z=0.65|x-0.5|+0.04\sin(2\pi x)\sin(2\pi y)$；既有平缓曲率也有一条穿过开放边界的锐脊。每个网格均检测到 N 条原始脊边，锁定 4 个外角与 2 个脊端点。

| 每边格数 N | 输入面 | 输出面 | 简化时间 | 进程峰值工作集 | 顶点及面心采样的最大竖向误差 |
|---:|---:|---:|---:|---:|---:|
| 512 | 524,288 | 131,072 | 0.697 s | 101.3 MiB | 7.20e-6 |
| 1024 | 2,097,152 | 524,288 | 3.001 s | 362.6 MiB | 1.80e-6 |
| 1536 | 4,718,592 | 1,179,648 | 7.152 s | 797.7 MiB | 8.08e-7 |

时间含建拓扑、输入检查、分类、所有简化轮次及输出压紧；**不含**造网格、文件 I/O、后续采样。内存为整个进程的 `PeakWorkingSetSize`，含输入 mesh 与临时数组，不只是二次型数组。三次均为 7 轮；样本有规则的价数分布，不能外推到任意扫描件或几何汤。最后一列针对解析函数，是采样诊断而非 Hausdorff 界。

```sh
./build/Release/grid_bench.exe 512 0.25
./build/Release/grid_bench.exe 1024 0.25
./build/Release/grid_bench.exe 1536 0.25
```

单配置生成器下使用 `./build/grid_bench`。Linux / macOS 上基准使用 `getrusage` 报告峰值 RSS；上述数值仅为本次 Windows 实测。

## 2. 真实扫描件和曲面误差

使用 [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/) 的 Bunny，`bunny/reconstruction/bun_zipper.ply`，仅转换坐标和三角形索引，无预处理或填洞。扫描数据不作为源码依赖。

- 默认参数，`--ratio 0.25`：**69,451 → 17,363 面**，26,075 次折叠，7 轮，简化时间 **0.116 s**（不含 OBJ 读写）。原始边界 223 条、锐边 550 条、锁定顶点 632 个。
- 最终 `max_chain_bound_rel = 0.000998283`，在默认的 0.001 特征预算内。它与下表的全表面抽样距离不是同一个指标。
- 用独立的 `surface_error` 在**两个方向**分别按三角形面积随机采样 50,000 点，种子 12345；每点用 AABB 树查询到另一张网格三角形（不是顶点）的最近距离。以原模型包围盒最长边为 1：

| 方向 | RMS 距离 | 采样最大距离 |
|---|---:|---:|
| 原网格 → 简化网格 | 0.000183217 | 0.00114702 |
| 简化网格 → 原网格 | 0.000184969 | 0.00155169 |

例如第二行 RMS 约为包围盒最长边的 **0.0185%**。双向测试可揭示单向采样容易漏掉的偏移；有限采样仍可能漏过小而重要的区域，**不是**连续曲面 Hausdorff 上界。对于自己的资产，除总体误差外还应检查任务关心的特征和局部薄壁。

复现（Bash；`awk` 段只针对该数据的 ASCII PLY，不是通用 PLY 导入器）：

```sh
curl -fL https://graphics.stanford.edu/pub/3Dscanrep/bunny.tar.gz -o build/bunny.tar.gz
tar -xOzf build/bunny.tar.gz bunny/reconstruction/bun_zipper.ply | awk '
$1=="element" && $2=="vertex" {n=$3}
$1=="end_header" {data=1;next}
data && n>0 {print "v",$1,$2,$3;--n;next}
data {if ($1!=3) exit 1; print "f",$2+1,$3+1,$4+1}' > build/bunny.obj
./build/Release/mesh_simplify.exe build/bunny.obj build/bunny-lod.obj --ratio 0.25
./build/Release/surface_error.exe build/bunny.obj build/bunny-lod.obj 50000
```

## 3. 自动化检查

```sh
ctest --test-dir build -C Release --output-on-failure
```

当前 Release 构建（含基准工具）5/5 个 CTest 通过。内置 CLI 对四个非理想原始 OBJ 的独立测试见[自动拓扑处理实测](topology.md#从原始文件验证)。`mesh_invariants` 用独立的输出面表检查重复面、边入射与绕序、顶点 link 连通性、Euler 示性数、连通分量和边界环数，而不是仅验证“程序跑完了”。其中包括：

- 折纸状开放网格：整条锐脊仍连续、两侧仍有显著法线夹角，端点与角点位置精确不变。
- 细分立方体可还原为 8 点 12 面；未细分的锐边立方体要求 6 面时保留 12 面。关闭锐边检测的四面体壳仍因拓扑条件不能缩塌。
- 闭合球面指定奇数目标 101，停在 102，不向下超删；验证无边界、朝外绕序及径向偏差。
- 弯曲圆环边界：容差为零时保持原多段线；放宽后检查内外两个环均在，独立计算原始所有边界顶点到对应输出环的最近距离并对照累计预算。
- 平面上手工标记的折线与锚点；核查输出特征标签、新顶点索引与几何跨度。两个独立分量，以及远离原点的世界坐标。
- 拒绝非流形边、断开的面扇、重复面、绕序冲突、退化/越界面、非有限坐标与非法选项。

`topology_recovery` 覆盖干净网格与原内核的一致性、可/不可换边的退化面、蝴蝶结、共边壳、反向重面、平衡但配对不唯一的共边、带真实开放边界的冻结/接回，以及坐标相同但索引不同的接口点。`cli_contract` 检查三角 OBJ、负索引、目标与模式参数、错误退出码、残留缺陷警告及拓扑处理失败不覆盖旧输出；`sampled_distance` 用相同及平行偏移的三角片校验距离评估器。

`paint_preservation` 将有双色分界和面内小色块的平面保留 25% 父面；检查两个单色区的覆盖范围和面积，以及小色块的父面坐标、角点顺序、子面和色号。另覆盖冻结区接回与正反重面有不同涂色的修复。`cli_contract` 也检查 `.facet.json` 的读写、约束受限结果和非法涂色输入。

另用 painter 自身的 `newProject`、`projectStroke` 和 `deserialize` 做过一次端到端对照：20 × 20 格的双色平面，加跨面笔带和底色擦除，默认参数下 **800 → 200 父面**，46 个多色父面保留。按重心权重还原子面后，在同一平面上的 250 × 250 个采样点对照原、输出标签，**0 个不同、0 个未覆盖**。这是对该样例的色区检查，不是对所有曲面或光照的像素误差保证。
