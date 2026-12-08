# 验证与实测

## 原生宽度索引

将网格索引从 32 位迁移到 `std::size_t`，基线为 `077069b`，两版的 gpf mesh 依赖均为 `ea3d185`。Apple M4、16 GiB、AppleClang 21，单线程 Release；两版各预热一次，交替顺序测七次，取中位数。简化耗时含拓扑构造和输出压紧，不含 OBJ I/O 或造网格；RSS 为整进程峰值。

| 输入 | 输出面数 | 简化耗时：32 位 → `size_t` | 峰值 RSS：32 位 → `size_t` |
|---|---:|---:|---:|
| 闭合模型（2,063,860 面） | 515,966 | 1.573 → 1.614 s（+2.6%） | 571.80 → 595.78 MiB（+4.2%） |
| 开放网格（2,097,152 面） | 524,288 | 0.443 → 0.459 s（+3.5%） | 578.98 → 627.05 MiB（+8.3%） |

闭合模型每轮的输出 OBJ 均通过逐字节 `cmp`，端到端耗时（含 I/O）中位数从 1.89 s 到 1.93 s。开放网格的折叠次数（787,924）和最大采样竖向残差（`1.79801e-6`）一致。这是本机的两组样例，不代表其他网格或平台。

复现可沿用下节的命令：将 `git archive aed661a` 改为 `git archive 077069b`，两版使用同一个依赖版本；循环索引改为 `0 1 2 3 4 5 6 7`，第 0 轮只预热。闭合模型每轮用 `cmp` 比较两版 OBJ。本次原始日志在 `build/index-size-t-ab/`。

## 分桶优先队列

与上一版分轮排序 `aed661a` 比较。两版使用同一个 `ManifoldMesh`，闭合模型和带锐脊的开放网格与下节相同，均保留约 25% 面数。Apple M4、AppleClang 21，单线程 Release；先预热，再交替顺序跑五次，取中位数。简化耗时含拓扑构造和输出压紧，不含 OBJ I/O 或造网格。

| 输入 | 输出面数 | 分轮排序 | 分桶队列 | 耗时下降 | 峰值 RSS：分轮 → 分桶 |
|---|---:|---:|---:|---:|---:|
| 闭合模型（2,063,860 面） | 515,966 | 2.173 s | 1.424 s | 34.5% | 571.77 → 571.80 MiB |
| 开放网格（2,097,152 面） | 524,288 | 0.567 s | 0.403 s | 29.0% | 578.98 → 578.98 MiB |

同一轮实验中，直接用 `std::priority_queue` 做惰性重评分的原型分别用了 2.461 s 和 1.415 s，故通用路径采用分桶队列。以上实测不保证在任意输入上都更快。

闭合输出均通过严格模式回读。固定相机与光照的三视角对照未见明显的轮廓或细节差异。两版对原模型双向各采样 50,000 点，距离以原包围盒最长边归一化：

| 方向 | RMS：分轮 → 分桶 | 采样最大距离：分轮 → 分桶 |
|---|---:|---:|
| 原网格 → 简化网格 | 1.571e-5 → 1.606e-5 | 5.647e-4 → 9.154e-4 |
| 简化网格 → 原网格 | 1.554e-5 → 1.600e-5 | 5.410e-4 → 5.848e-4 |

整体误差相近，但局部最大偏差并非处处更小；这不是连续曲面误差上界。开放网格在顶点和面心的最大采样竖向残差从 `1.79903e-6` 到 `1.79801e-6`。本次原始日志和渲染对照（上旧下新）保存在 `build/decimate-queue.9cMOnb/results/`。

复现（macOS，Bash，从项目根目录执行；需要下节的闭合输入）：

```sh
work=build/decimate-queue-repro
mkdir -p "$work/old-src"
git archive aed661a | tar -x -C "$work/old-src"
cmake -S "$work/old-src" -B "$work/old" -DCMAKE_BUILD_TYPE=Release \
    -DFM_GPF_MESH_SOURCE_DIR="$PWD/../mesh"
cmake -S . -B "$work/new" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/old" --parallel
cmake --build "$work/new" --parallel
input=build/398259-creases-ridge25-bandfit.obj
for i in 0 1 2 3 4 5; do
    order="old new"
    if (( i % 2 )); then order="new old"; fi
    for mode in $order; do
        /usr/bin/time -l "$work/$mode/mesh_simplify" "$input" \
            "$work/$mode.obj" --topology strict --faces 515966 > "$work/closed-$mode-$i.log" 2>&1
        "$work/$mode/grid_bench" 1024 0.25 > "$work/open-$mode-$i.log"
    done
done
for mode in old new; do
    "$work/new/surface_error" "$input" "$work/$mode.obj" 50000
done
```

## 1. ManifoldMesh 替换前后

以下为调度改用优先队列之前的历史对照。

- **闭合模型**：`build/398259-creases-ridge25-bandfit.obj`（2,063,860 面），以默认保护参数运行 `--topology strict --faces 515966`。`--ratio 0.25` 算出的目标为 515,965；闭合网格每次折叠删除两个面，不能在不超删的前提下达到奇数目标。
- **开放网格**：`grid_bench 1024 0.25`（2,097,152 面），含规则开放边界和一条锐脊，见第 2 节的解析曲面。

Apple M4、16 GiB、AppleClang 21，单线程 Release。三版各预热一次，再轮换顺序测量五次，取中位数。简化耗时含建拓扑、校验和输出压紧，不含文件 I/O 或造网格。峰值 RSS 是 macOS `/usr/bin/time -l` 报告的整进程数据。

| 输入 | 指标 | 旧半边数组 `ffc7188` | `ManifoldMesh` 专用三角建网（此前） | `ManifoldMesh::new_in()`（`aed661a`） |
|---|---|---:|---:|---:|
| 闭合模型 | 简化耗时 | 2.630 s | 2.150 s | 2.193 s |
| 闭合模型 | 端到端耗时（含 OBJ I/O） | 2.93 s | 2.45 s | 2.49 s |
| 闭合模型 | 峰值 RSS | 369.7 MiB | 451.9 MiB | 571.8 MiB |
| 开放网格 | 简化耗时 | 1.203 s | 0.568 s | 0.589 s |
| 开放网格 | 峰值 RSS | 358.0 MiB | 449.3 MiB | 579.0 MiB |

最后一列统一使用 `ManifoldMesh::new_in()` 分桶建网，拓扑索引仍为 `std::size_t`。简化器检查重复面和顶点面扇，通过 link condition 后调用通用折叠接口原地重接半边。相对旧半边数组，两组简化耗时分别下降 16.6% 和 51.0%。相对此前的专用建网，两组简化耗时中位数分别增加 2.0% 和 3.7%，峰值 RSS 分别多约 120 MiB 和 130 MiB。以上结果不能外推到所有网格或平台。

闭合模型均输出 **515,966 面**（流形），折叠 773,947 次、7 轮；输入锐边 13,395 条、锁定顶点 3,321 个，`max_chain_bound_rel` 为 `0.000679674`。每次对照均用 `cmp` 验证 OBJ **逐字节相同**。开放网格均输出 **524,288 面**，折叠 787,936 次、7 轮；用同一造网格代码导出的 OBJ 亦通过 `cmp`。两组输出均通过严格模式回读。

此前用 `surface_error` 对原闭合模型与同一份 LOD 双向各采样 50,000 点（距离除以原包围盒最长边）：

| 方向 | RMS 距离 | 采样最大距离 |
|---|---:|---:|
| 原网格 → 简化网格 | 1.57056e-5 | 5.64726e-4 |
| 简化网格 → 原网格 | 1.55364e-5 | 5.41012e-4 |

本轮日志与输出在 `build/decimate-new-in/`，其 `before/` 下保留了删除专用入口前的 Release 二进制。以下复现旧半边数组与 `aed661a` 的对照（macOS，Bash，从项目根目录执行；同级 `mesh` 使用更新后的源码）：

```sh
mkdir -p build/decimate-baseline-src build/decimate-manifold-src
git archive ffc7188 | tar -x -C build/decimate-baseline-src
git archive aed661a | tar -x -C build/decimate-manifold-src
cmake -S build/decimate-baseline-src -B build/decimate-repro-baseline -DCMAKE_BUILD_TYPE=Release
cmake -S build/decimate-manifold-src -B build/decimate-repro-manifold -DCMAKE_BUILD_TYPE=Release \
    -DFM_GPF_MESH_SOURCE_DIR="$PWD/../mesh"
cmake --build build/decimate-repro-baseline --parallel
cmake --build build/decimate-repro-manifold --parallel
input=build/398259-creases-ridge25-bandfit.obj
dir=build/decimate-repro-results
mkdir -p "$dir"
for i in 0 1 2 3 4 5; do   # 第 0 轮预热，其余取中位数
  order="baseline manifold"
  if (( i % 2 )); then order="manifold baseline"; fi
  for backend in $order; do
    /usr/bin/time -l "build/decimate-repro-$backend/mesh_simplify" "$input" \
      "$dir/$backend.obj" --topology strict --faces 515966 > "$dir/closed-$backend-$i.log" 2>&1
    /usr/bin/time -l "build/decimate-repro-$backend/grid_bench" 1024 0.25 \
      > "$dir/open-$backend-$i.log" 2>&1
  done
  cmp "$dir/baseline.obj" "$dir/manifold.obj" || exit 1
done
./build/decimate-repro-manifold/surface_error "$input" "$dir/manifold.obj" 50000
```

## 2. 百万面规则网格（原版历史数据）

以下是旧半边数组后端的历史结果，不代表新内核性能。平台：Windows x64，AMD Ryzen 7 H 255，系统报告物理内存 31.3 GiB；MSVC 19.52，CMake Release，CPU 单线程。每种尺寸独立启动一次进程，用默认参数保留 25% 面数。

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

## 3. 真实扫描件和曲面误差

以下 Bunny 实测来自原版后端。使用 [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/) 的 Bunny，`bunny/reconstruction/bun_zipper.ply`，仅转换坐标和三角形索引，无预处理或填洞。扫描数据不作为源码依赖。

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

## 4. 自动化检查

```sh
ctest --test-dir build -C Release --output-on-failure
```

本版简化器的 Release 和 Debug ASan/UBSan 均通过 6/6。回归覆盖通用分桶建网、非法边入射、折叠后面角顺序和属性、连续边界折叠后的顶点锚点，以及连通性错误与零面积面同时存在时的诊断顺序。内置 CLI 对四个非理想原始 OBJ 的独立测试见[自动拓扑处理实测](topology.md#从原始文件验证)。`mesh_invariants` 用独立的输出面表检查重复面、边入射与绕序、顶点 link 连通性、Euler 示性数、连通分量和边界环数，而不是仅验证“程序跑完了”。其中包括：

- 折纸状开放网格：整条锐脊仍连续、两侧仍有显著法线夹角，端点与角点位置精确不变。
- 细分立方体可还原为 8 点 12 面；未细分的锐边立方体要求 6 面时保留 12 面。关闭锐边检测的四面体壳仍因拓扑条件不能缩塌。
- 闭合球面指定奇数目标 101，停在 102，不向下超删；验证无边界、朝外绕序及径向偏差。极小四面体提供最便宜但不可折叠的边，验证拒绝后仍能继续简化同一输入中较贵的开放片。另有一环变化后重新尝试被拒边，以及只剩一个面预算时沿开放边界折叠的回归。
- 弯曲圆环边界：容差为零时保持原多段线；放宽后检查两个环、边界标签与累计偏差的迁移。每个原始边界点须落在同一环某条保留边的偏差界内。
- 平面上手工标记的折线与锚点；核查输出特征标签、新顶点索引与几何跨度。两个独立分量，以及远离原点的世界坐标。
- 拒绝非流形边、断开的面扇、重复面、绕序冲突、退化/越界面、非有限坐标与非法选项。

`topology_recovery` 覆盖干净网格与原内核的一致性、可/不可换边的退化面、蝴蝶结、共边壳、反向重面、平衡但配对不唯一的共边、带真实开放边界的冻结/接回，以及坐标相同但索引不同的接口点。`cli_contract` 检查三角 OBJ、负索引、目标与模式参数、错误退出码、残留缺陷警告及拓扑处理失败不覆盖旧输出；`sampled_distance` 用相同及平行偏移的三角片校验距离评估器。

`paint_preservation` 将有双色分界和面内小色块的平面保留 25% 父面；检查两个单色区的覆盖范围和面积，以及小色块的父面坐标、角点顺序、子面和色号。另覆盖冻结区接回与正反重面有不同涂色的修复。`cli_contract` 也检查 `.facet.json` 的读写、约束受限结果和非法涂色输入。

`paint_reprojection` 将一个倾斜平面的 **128 个多色父面减到 2 个**（锁边对照组无法折叠），逐点、逐索引与纯几何 LOD 对照。源父面的共边有彼此不匹配的画笔切点；测试核对输出各色面积、各源子面内的标签和密集采样，包括边长仅占原面 0.2% 的小色块。本机 MSVC Release 的一次运行中，密集样例的涂色转移约 **16 ms**（不含几何简化、序列化或检验；测试日志单独打印时间，不设性能通过阈值）。域外约束仍参与求交，复杂输入的开销可能增加；只有确定分离的整环才会提前排除。

- **先求交、提取域内、再着色**：覆盖三个源顶点都在目标外的大幅 UV、色线穿过两条目标边、轮廓重边、只在角点或边接触，以及色线在目标内或目标外相交。用解析色面积和色界两侧的探针核对标签，不依赖 CDT 对角线。倾斜目标面的共边切点即使相距不足 `1e-12`，也不焊接。
- **区分局部近似与整面回退**：阶段测试先验证真实窄色带仍带原始标签，再验证仅最小条带宽度低于 `1e-12` 的同色连通块按共边总长度并入邻色，等长取较小色号。宽色块中的瘦三角形、超过阈值的窄带和直接复制的原画保留。等宽的覆盖缺口（包括重心会舍入到边上的缝）与无法写成有效重心分区的求交结果，都计作整面 16 等分采样回退，而不是薄色块吸收。
- **序列化与回归**：往返后检查有序角点、点索引都被引用、无域外 UV、子面正向、总面积覆盖父面且通过 `subdivision_error`。另测凸起削平后的色区投影、最近层与等深顺序、断开的薄层不串色、正反重面修复及冻结区拼接。

以下是改用未裁剪约束前，同一份 painter 实际工程（20 × 20 格双色平面，含跨面笔带和底色擦除）的对照数据：

| 方法 | 输入 → 输出父面 | 输出多色父面 | 采样回退父面 | 62,500 个平面采样点色号不同 / 未覆盖 |
|---|---:|---:|---:|---:|
| `protect --ratio 0.25` | 800 → 200 | 46（原面保留） | — | 0 / 0 |
| `reproject --ratio 0.25` | 800 → 200 | 45（新划分） | 0 | 0 / 0 |
| `reproject --faces 2` | 800 → 2 | 2（新划分） | 0 | 0 / 0 |

原工程含 972 个画笔子面（含单色父面的单子面记录）；去掉同色区内冗余边后，两份 `reproject` 输出分别为 544 和 205 个画笔子面。它们均经过 painter 自身的 `deserialize`；再用 `projectStroke` 加一笔、保存到 JSON，并重新导入校验。以上是对这些样例的色区检查，不是对任意曲面或光照的像素误差保证。
