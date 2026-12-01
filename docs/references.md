# 相关研究与实现取舍

下列是针对“静态三角网格、几何特征、百万面规模”选择的代表工作，不是穷尽性的综述。SIGGRAPH、SIGGRAPH Asia、Eurographics、I3D、EGSR、SCA、HPG 是会议或专题研讨会；论文有的发表在 TOG / Computer Graphics Forum，有的发表在独立会议论文集。链接指向作者项目页、出版记录或原文。

| 来源 | 工作 | 对这份实现的影响 |
|---|---|---|
| SIGGRAPH 1997 | Garland & Heckbert, [Surface Simplification Using Quadric Error Metrics](https://www.cs.cmu.edu/~garland/quadrics/quadrics.html) | 核心依据：原始面的平方平面距离可以压缩成可相加的二次型。这里增加了面积权重、锚定项和硬约束；只缩网格边，不采用原文允许的任意邻近点对聚合。 |
| SIGGRAPH 1996 | Hoppe, [Progressive Meshes](https://hhoppe.com/proj/pm/) | 边折叠可用于逐步构建 LOD；同时提醒几何、离散和连续外观属性是不同问题。这里输出单个 LOD，不记录可逆 vertex split 流，也不保纹理。 |
| SIGGRAPH Asia 2015 / TOG | Jakob et al., [Instant Field-Aligned Meshes](https://rgl.epfl.ch/publications/Jakob2015Instant) | 该工作用场对齐重网格化并让网格边对齐、吸附到显著特征。这里要保留输入网格的特征图，只做受限折叠，不生成新场或四边形网格。 |
| Eurographics 2020 / CGF | Trettner & Kobbelt, [Fast and Robust QEF Minimization using Probabilistic Quadrics](https://www.graphics.rwth-aachen.de/publication/03308/) | 指出经典二次型的病态极小化问题，提出概率二次型。这里采用较简单的面积缩放各向同性正则、相对主元检验和线段候选，**不是**概率二次型复现。 |
| I3D 2007 | DeCoro & Tatarchuk, [Real-time Mesh Simplification Using the GPU](https://gfx.cs.princeton.edu/pubs/DeCoro_2007_RMS/index.php) | GPU 上的二次型顶点聚类适合吞吐量优先的任务。空间相近并不等于拓扑相邻，这里不按空间格直接合点，以免把薄壳两侧或邻近独立零件焊在一起。 |
| Eurographics Symposium on Rendering 2021 | Hasselgren et al., [Appearance-Driven Automatic 3D Model Simplification](https://diglib.eg.org/handle/10.2312/sr20211293) | 用可微渲染从图像差异联合优化几何和着色。它回答的是外观保真问题；仅靠几何 QEM 无法替代这种图像空间目标。 |
| ACM SIGGRAPH / Eurographics Symposium on Computer Animation 2006 | Huang, Chen & Chuang, [Progressive Deforming Meshes based on Deformation Oriented Decimation and Dynamic Connectivity Updating](https://diglib.eg.org/handle/10.2312/SCA.SCA06.053-062) | 面向动画要度量形变，并考虑跨帧连通性。这里的特征检测、误差和锁点都针对一个静态姿态，不把结果宣传为保蒙皮或保动画。 |
| High Performance Graphics 2015 | Legrand & Boubekeur, [Morton Integrals for High Speed Geometry Simplification](https://doi.org/10.1145/2790060.2790071) | 该方法沿 Morton 次序累积二次型，以层次自适应方式并行抽取样本。这里选择不同取舍：连续数组控制内存，但每次提交真正的边折叠，检查局部流形与特征约束。没有使用 Morton 积分或 GPU。 |

**拓扑依据：** Dey, Edelsbrunner, Guha & Nekhayev, [Topology Preserving Edge Contraction](https://pub.ista.ac.at/~edels/Papers/1999-03-TopologyPreservingContraction.pdf), *Publ. Inst. Math. (Beograd)* 66 (1999), 23–45。link condition 比“共同邻点的数量等于入射面数”更强；四面体壳是后者不足的直接反例。实现针对一致定向的三角二维流形，额外保护边界和标记的 1 维特征子图，不声称支持论文所讨论的一切复形。

**组合方案：** 平面 QEM 是误差排序依据；链点折叠的累计偏差账本、端点选择、硬锁点，以及分轮排序和即时验收，是本项目为上述需求组合的实现策略。并没有把这些规则归于某一篇论文，也不宣称这是一种经同行评审的新算法。
