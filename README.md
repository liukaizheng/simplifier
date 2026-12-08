# 保特征的三角网格简化器

用于**静态几何 LOD**：在普通曲面上用面积加权 QEM 选择折叠；把开放边界、锐边和用户指定的棱线视为不可随意穿越的折线图。平直棱线可以大幅删点，弯曲棱线受偏差预算约束，角点、分叉点和指定锚点保留原坐标。支持几何 OBJ 和 Facet Studio（painter）V1 涂色工程。内部拓扑使用 `gpf::ManifoldMesh`（`gpf/manifold_mesh.hpp`），公开 API 使用 `fm::Mesh` 输入输出。

[同机对照](docs/validation.md#分桶优先队列)中，闭合模型从 **2,063,860 面减至 515,966 面**，分桶优先队列将简化耗时从 2.173 秒降至 1.424 秒，峰值内存基本不变。折叠顺序有所变化，双向采样的整体曲面误差接近旧版。

- [CLI 自动处理非流形输入：策略、诊断、百万面实例](docs/topology.md)
- [算法、误差界和复杂度](docs/algorithm.md)
- [按会议组织的文献与取舍](docs/references.md)
- [实测数据、质量检查与复现方法](docs/validation.md)

## 编译与运行

需要 64 位 C++23 工具链（标准库支持浮点 `std::from_chars` / `to_chars`）、使用分桶 `new_in()` 的 `gpf::ManifoldMesh`，以及涂色转移所用的 `gpf::algorithm`。从源码构建 `gpf-algorithm` 需要 CMake ≥ 3.24；如果已提供该目标，简化器本身需要 CMake ≥ 3.20。公开头文件不依赖 GPF，仍可从 C++17 调用。

默认使用同级的 `../mesh`；若不在该位置，配置时加 `-DFM_GPF_MESH_SOURCE_DIR=/path/to/mesh`。使用已安装的包时，设 `-DFM_GPF_MESH_SOURCE_DIR=` 并通过 `gpf_DIR` 或 `CMAKE_PREFIX_PATH` 指向安装。

如果上层工程没有提供 `gpf::algorithm` 目标，默认使用同级的 `../gpf-algorithm`，也可用 `-DFM_GPF_ALGORITHM_SOURCE_DIR=/path/to/gpf-algorithm` 指定。该源码构建复用已选定的 `gpf::mesh`，并通过 CPM 解析 predicates（及其 SIMDe 依赖）和 Eigen。可用 `CPM_SOURCE_CACHE` 复用缓存，也可用 `CPM_predicates_SOURCE`、`CPM_SIMDE_SOURCE` 和 `CPM_Eigen3_SOURCE` 指向本地源码（若要跳过对已安装 Eigen 的查找，加 `-DCPM_DOWNLOAD_Eigen3=ON`）。

**Windows / Visual Studio**，在项目根目录执行：

```sh
cmake -S . -B build -A x64
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
./build/Release/mesh_simplify.exe input.obj lod.obj --ratio 0.25
```

**Linux / macOS，单配置生成器**：

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/mesh_simplify input.obj lod.obj --faces 500000 --sharp-angle 40 --feature-tol 0.001
```

`--ratio 0.25` 是**保留** 25%，不是删除 25%；按**原始输入面数**向上取整，修复中局部重三角化不会重算目标。它与 `--faces N` 二选一。算法不为了凑数而越过目标继续删面。已满足目标时仍检查输入。若还高于目标，但没有本算法允许的折叠，**仍会写出有效结果**，报告 `constraint_limited`。例如，锐边立方体的 12 个三角面不能在保留 8 个角点和原拓扑的同时减到 6 面。

| 参数 | 默认 | 含义 |
|---|---:|---|
| `--paint-mode MODE` | `reproject` | 仅 `.facet.json`：先按几何简化，再转移涂色；`protect` 使用原来的锁边模式 |
| `--topology MODE` | `auto` | `auto`：能修则修，歧义区域冻结；`repair-only`：无法得到流形则报错；`strict`：不做预处理 |
| `--sharp-angle D` | 40° | 相邻面法线夹角 ≥ D 标为锐边；取 180 关闭自动锐边，不关闭边界保护 |
| `--corner-angle D` | 35° | 特征链转角 ≥ D 锁点，直线转角为 0°；取 180 只关闭此转角判据 |
| `--feature-tol T` | 0.001 | 特征链几何偏差预算 = T × 原模型包围盒最长边；不是全曲面误差阈值 |
| `--normal-angle D` | 65° | 每次折叠时，存活面的法线相对**上一步**最多转 D 度，取值 (0,90]，始终禁止翻向 |

**调参例子：** 长 2 m 的机械件，若要求已标记的折线偏差不超过 0.2 mm，用 `--feature-tol 0.0001`。若扫描噪声造成大量伪棱线，可提高 `--sharp-angle`；若重要浅槽没有达到二面角阈值，应通过库接口显式标记，而不是认为 QEM 会自动识别其语义。

**直接传原始 OBJ 即可，无需 Python、修复副本或按模型选择脚本。** 默认先用严格内核；遇到可处理的输入问题才尝试保形换边或按面扇拆分索引，不按空间距离焊接。面扇配对有歧义时，固定缺陷及接口，简化其余区域后按原索引接回。全过程不为达到面数而放宽特征阈值。

CLI 退出码：`0` 满足目标，`2` 约束限制但输出成功，`1` 参数、网格或 I/O 错误。**退出码不是流形证明**：看 `topology_path=direct|repaired|frozen` 和 `output_topology=manifold|defects_retained`。若下游要求流形，使用 `--topology repair-only`；无法验证修复时不写结果。流形可以有开放边界，也不等价于无自交。

## 保留 painter 的涂色

在 painter 中点「保存工程」，把下载的 **`.facet.json`** 直接交给简化器，再用 painter 的「导入」打开输出即可继续涂色：

```sh
./build/Release/mesh_simplify.exe painted.facet.json painted-lod.facet.json --ratio 0.25
```

- `--ratio` / `--faces` 数的是**父网格三角形**，不把画笔细分算入面数。不要经 OBJ 中转：OBJ 不含这份涂色，CLI 会拒绝混用两种格式。
- **默认 `reproject`（几何优先）**：色号、颜色分界和多色父面都不约束折叠；锐边、开放边界等几何约束仍生效。简化后按每个存活面的来源找到同侧原面，沿新面的法线投影。每个需要重划分的父面只做一次约束 Delaunay 三角化：新父面的三边是唯一外轮廓，未裁剪的源父面边和涂色色界是普通约束，不是孔洞。先分割相交边，再按外轮廓提取域内子三角形。求交前不按距离合并切点，也不把靠近轮廓的色线吸到边上。
- **先着色，再清理**：用域内子三角形的重心在原色区里取色，接近色界时做精确比较。重叠时选法向距离绝对值最小的覆盖色区，同距按原面和子三角形编号排序；不为深度次序变化增加分割线。只有新分区完整且有效，才会吸收薄色块：以目标面的单位重心 UV 度量，同色共边连通块的最小条带宽度小于 `1e-12` 时，可并入共享边总长最大的邻色（等长取较小色号）。这是局部颜色近似，不是最小角保证。随后尝试在保留外轮廓和剩余色界的前提下去除冗余子面；整面同色只写一条单色记录。直接复制的原画和采样结果不做薄色块吸收。
- **如何判断结果**：`copied_faces` 是直接复制的父面数，`projected_faces` 是按色区投影（包括清理过薄色块的投影）或局部全同色转移的父面数。只要有正面积单元未被任何投影色区覆盖，哪怕缺口很窄，或数值上无法写出有效的重心分区，就丢弃整面的投影结果。此时改在该父面上用每边 16 等分的三角格，从同一个原面片区按最近原表面取色。`sampled_faces` 是整面回退数，非零会发出警告，窄笔画和小色岛可能丢失。不会跨到不连通的薄层取色，但被简掉的结构无法无损恢复。
- **保留旧行为**：加 `--paint-mode protect` 可把不同色号（含底色 `0`）的共边当作特征线，并锁住多色父面的三个角、原样保留其子面。需要优先保留原笔画而不强求面数时选它；涂色密集时可能 `constraint_limited`。
- 两种模式均支持 `auto` / `repair-only` / `strict`。默认模式允许按纯几何规则修复和冻结；来源编号会随修复和拼接传递，未动的重合面不会因位置相同而交换涂色。**几何面数不是涂色复杂度**：保留精细边界仍需相应的画笔子面，文件大小和 painter 的绘制开销不一定按面数比例下降。`paint_subtriangles_out` 可查看实际画笔子面数；`paint_transfer_seconds` 与纯几何的 `simplify_seconds` 分开计时。

库调用：包含 `facet_paint.hpp`。几何优先时保留原工程，来源编号只在内存中使用，不需要额外的输入或旁路文件：

```cpp
auto original = fm::read_facet(path);
auto lod = fm::make_transfer_mesh(original);
fm::simplify(lod, target);
fm::PaintTransferStats paint;
auto painted = fm::reproject_paint(original, std::move(lod), &paint);
fm::write_facet(output, painted);
```

旧的 `fm::simplify(original.mesh, target)` 仍使用保护模式；`mesh.face_paint` 只存紧凑的色号或细分 ID，详细涂色在 `original.details` 中。

## 生成编译数据库

安装 mise 和 Nushell（`nu`）后，在项目根目录执行：

```sh
mise run compile-commands
```

首次运行若提示配置未受信任，先执行 `mise trust`。任务使用独立的 Ninja 目录 `build/compile-db/` 生成 `build/compile_commands.json`，无需编译项目，也不会改变现有 Visual Studio 构建配置。

Windows 需要 Visual Studio 或 Build Tools 的 MSVC x64 工具和 Windows 10/11 SDK。脚本会在 Nushell 中定位工具链，不调用 `cmd.exe`；CMake 和 Ninja 可来自 `PATH` 或 Visual Studio 的 CMake 工具组件。Linux / macOS 需要在 `PATH` 中有 CMake 和 Ninja。

## 代码格式化

C++ 代码使用 [`.clang-format`](.clang-format)，每级缩进 4 个空格，不使用 Tab。`if`、`else` 分支及循环体即使只有一条语句也要加大括号，保留 `else if` 写法。自动补括号需要 `clang-format` 15 或更新版本，正常编译不需要安装。

将 `clang-format` 加入 `PATH` 后，在项目根目录执行：

```sh
cmake -S . -B build
cmake --build build --target format
```

`format` 会原地格式化 `include/`、`src/`、`bench/` 和 `tests/` 下的 `.cpp` 和 `.hpp` 文件。如果工具不在 `PATH`，可在配置时传入 `-DCLANG_FORMAT_EXECUTABLE="工具的完整路径"`。只格式化单个文件可运行 `clang-format -i src/main.cpp`。

## 接入自己的 C++ 工程

链接 CMake target `feature_mesh`，包含 [`feature_mesh.hpp`](include/feature_mesh.hpp)。可直接传入顶点和三角形数组，无需经 OBJ 中转。索引直接使用 `std::size_t`；从固定宽度索引的旧版升级时，须重新编译调用方及库。

```cpp
#include "feature_mesh.hpp"

fm::Stats make_lod(fm::Mesh& mesh, std::size_t wanted_faces,
                   const std::vector<std::array<std::size_t, 2>>& cad_edges,
                   const std::vector<std::size_t>& anchors,
                   std::vector<fm::FeatureEdge>& lod_features) {
    fm::Options opt;
    opt.sharp_angle_deg = 40.0;
    opt.feature_tolerance = 1e-3;
    opt.crease_edges = cad_edges;    // 原网格中的实际边，0-based
    opt.pinned_vertices = anchors;   // 必须是被面引用的原顶点
    return fm::simplify(mesh, wanted_faces, opt, &lod_features);
}
```

`mesh` 原地变为简化结果，顶点索引已重新编号。可选的 `lod_features` 含输出边两端的新索引、是否为边界、该段的累计偏差上界；不用时省略第四个参数即可。最简调用是 `auto s = fm::simplify(mesh, 500000);`，检查 `s.output_faces` 和 `s.target_reached`，不要假定目标总能精确达到。

## 输入契约与保证边界

- **库函数 `fm::simplify` 与 `--topology strict`** 仍只接受绕序一致的三角二维流形，可以开放、有洞、有多个分量。重复面、退化面、非流形边、蝴蝶结顶点、绕序冲突会报错。内核移除孤立顶点；错误信息的 face / vertex 索引从 0 开始。
- **CLI 默认的 `auto` 模式**另有自动预处理层；冻结输出可能保留原拓扑缺陷。越界/重复顶点索引、非有限坐标、无法安全换边的零面积面等仍拒绝，不会通过删面、挪点、猜测焊接或放松约束来掩盖错误。
- OBJ 使用 `v x y z`、三角形 `f`；支持负索引及 `v/vt/vn`、`v//vn` 引用。只读几何索引，忽略材质、法线、UV 和分组；不支持多边形自动三角化、带额外颜色/齐次分量的 `v` 行。输出只有 `v`、`f`。
- 对 `.facet.json` 另保留上述逐面涂色。除此之外保护的是**检测或指定的几何特征图**，不是所有细微纹理、所有二面角的数值或动画形变。能约束原特征折线到输出折线的偏差；**不能**将其当作全曲面 Hausdorff 误差或体积保证。
- 检查局部拓扑、退化和翻面；不做远处三角形间的全局自交/碰撞检测。需要无自交、UV 接缝、蒙皮或图像空间外观保证的资产，需另加相应约束与验证。
- 这是 CPU 单线程、全内存实现，非流式/非 GPU 算法。索引容量随平台，百万级实际瓶颈是内存和局部价数，见[索引宽度实测](docs/validation.md#原生宽度索引)。
