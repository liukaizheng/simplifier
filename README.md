# 保特征的三角网格简化器（C++17）

用于**静态几何 LOD**：在普通曲面上用面积加权 QEM 选择折叠；把开放边界、锐边和用户指定的棱线视为不可随意穿越的折线图。平直棱线可以大幅删点，弯曲棱线受偏差预算约束，角点、分叉点和指定锚点保留原坐标。支持几何 OBJ 和 Facet Studio（painter）V1 涂色工程，没有第三方库依赖。

实测单线程 Release 在含一条锐脊的曲面上将 **4,718,592 面减至 1,179,648 面，7.15 秒，进程峰值工作集 798 MiB**。这是内存中简化的时间，不含 OBJ 读写，不是对任意网格的耗时承诺。另有 Stanford Bunny 的双向采样误差结果。

- [CLI 自动处理非流形输入：策略、诊断、百万面实例](docs/topology.md)
- [算法、误差界和复杂度](docs/algorithm.md)
- [按会议组织的文献与取舍](docs/references.md)
- [实测数据、质量检查与复现方法](docs/validation.md)

## 编译与运行

需要 64 位 C++17 工具链（标准库支持浮点 `std::from_chars` / `to_chars`）和 CMake ≥ 3.16。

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
- **单色区域**内照常简化。不同色号（包括底色 `0`）相邻时，共边按特征线处理；即使 `--sharp-angle 180` 也不会关闭色界保护。若希望单色块轮廓更贴近原边线，可调小 `--feature-tol`。
- **同一父面内有多个色号**时，固定该面的三个角，原样写回它的重心坐标、子三角形和色号。因此细线、小色岛、擦除形成的孔不会被“整面取多数色”抹掉。不会把每个画笔子面都变成一个新的几何面；完全同色的细分会合并成标准单色记录。
- 彩色模型仍支持 `auto` / `repair-only` / `strict`。修复只在不破坏涂色时改变三角划分；例如重合的正反两面如果都含笔画细节，`auto` 会冻结而不是猜测颜色归属。输出的 `mixed_faces_preserved` 是保留的多色父面数。
- 这是**涂色优先**的取舍：若大部分面都含笔画边界，可能报告 `constraint_limited`（退出码 `2`），但仍写出可编辑的工程。单色面的形状和光照仍可能随几何 LOD 改变，不承诺任意视角逐像素相同。

库调用也无需中转：包含 `facet_paint.hpp`，依次调用 `auto p = fm::read_facet(path);`、`fm::simplify(p.mesh, target);`、`fm::write_facet(output, p);`。请保留整个 `FacetProject`：`mesh.face_paint` 只存紧凑的色号或细分 ID，详细涂色在 `p.details` 中。

## 代码格式化

C++ 代码使用 [`.clang-format`](.clang-format)，每级缩进 4 个空格，不使用 Tab。`if`、`else` 分支及循环体即使只有一条语句也要加大括号，保留 `else if` 写法。自动补括号需要 `clang-format` 15 或更新版本，正常编译不需要安装。

将 `clang-format` 加入 `PATH` 后，在项目根目录执行：

```sh
cmake -S . -B build
cmake --build build --target format
```

`format` 会原地格式化 `include/`、`src/`、`bench/` 和 `tests/` 下的 `.cpp` 和 `.hpp` 文件。如果工具不在 `PATH`，可在配置时传入 `-DCLANG_FORMAT_EXECUTABLE="工具的完整路径"`。只格式化单个文件可运行 `clang-format -i src/main.cpp`。

## 接入自己的 C++ 工程

链接 CMake target `feature_mesh`，包含 [`feature_mesh.hpp`](include/feature_mesh.hpp)。可直接传入顶点和三角形数组，无需经 OBJ 中转。

```cpp
#include "feature_mesh.hpp"

fm::Stats make_lod(fm::Mesh& mesh, std::size_t wanted_faces,
                   const std::vector<std::array<fm::Index, 2>>& cad_edges,
                   const std::vector<fm::Index>& anchors,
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
- 这是 CPU 单线程、全内存实现，非流式/非 GPU 算法。使用 32 位索引（`3 × 面数 < UINT32_MAX`），百万级实际瓶颈是内存和局部价数。
