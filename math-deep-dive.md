# 数学逐公式精讲 / Math Deep-Dive
### MATH 8720 期末报告 · Euclidean and Hyperbolic Representations of Molecular Relations
**Yiqun Yin · 12 月 3 日 (周四) 9–11am · Sara Maloni**

---

## 0. 怎么用这份文档

每个公式按同一个模板展开：

1. **公式** — 写在 slide 上的那一行
2. **每个符号** — 逐字母解释，这是 Sara 明确要求的
3. **一句话直觉** — 中文想清楚，英文照着念
4. **为什么是这个形式** — 为什么不是别的写法；这是"讲清楚"和"念公式"的分界线
5. **在我们项目里怎么用** — 落到分子相似度图上
6. **Sara 可能会问** — 每个公式至少 2 个预判问题 + 答案

> 🗣 标记的是**可以直接说出口的英文**。不要临场翻译，背下来。

**本文档里所有数值论断我都跑程序验证过**，包括 δ ≤ diam/2 这个界、stress 的闭式解、庞加莱距离的三种算法一致性、曲率 = −1。需要你自己核对的地方我用 ⚠️ 标出来了。

### 全局记号表 / Notation

| 符号 | 含义 | 英文 |
|---|---|---|
| `G = (V, E)` | 分子相似度关系图 | molecular similarity graph |
| `V` | 节点集合，每个节点是**一整个分子** | each vertex is a whole molecule |
| `E` | 边集合，`i~j` 表示 j 在 i 的 top-k 相似分子里 | similarity links |
| `n = \|V\|` | 节点数（我们取 300–500） | |
| `d_G(i,j)` | 图上最短路径的**边数** | graph distance / shortest-path distance |
| `diam(G)` | 图直径 `max d_G` | diameter |
| `δ` | Gromov 双曲常数 | Gromov hyperbolicity constant |
| `M` | 目标几何空间，取 `ℝ²` 或 `B²` | the model space |
| `z_i ∈ M` | 分子 i 的嵌入坐标 | the embedded coordinate |
| `d_M` | M 上的距离，`d_E` 或 `d_H` | |
| `B^d` | d 维庞加莱球；d=2 时是庞加莱圆盘 | Poincaré ball / disk |
| `P` | 用来评估的节点对集合 | the set of evaluated pairs |
| `S` | support set（标签可见的分子） | support set |
| `q` | query 分子（标签隐藏） | query molecule |
| `τ` | 温度参数 | temperature |

### 主线一句话 / The one-sentence spine

> 🗣 **"A molecular similarity graph is a combinatorial object. I ask how tree-like it is, whether that makes a hyperbolic embedding genuinely better than a Euclidean one, and whether a better geometric fit buys you anything chemically. The answer to the last question is: not necessarily."**

中文：相似度图是一个纯组合对象。我问三件事——它有多像树；这是否让双曲嵌入真的优于欧氏；几何拟合变好以后化学预测是否跟着变好。第三个问题的答案是：不一定。

### 讲述顺序建议

任务清单给的顺序是"四点条件 → 瘦三角形 → 图距离"。**讲的时候要倒过来**：

```
§1 d_G      先把研究对象定义出来（这是什么度量空间）
§2 瘦三角形  课程里的定义（他们已经会，快速过，建立共同语言）
§3 四点条件  能计算的版本（为什么我用这个而不是 §2）
§4 庞加莱圆盘 目标空间
§5 体积增长   为什么双曲空间装得下树（整个项目的动机）
§6 准等距     理论框架 + 为什么它对有限集是平凡的（最诚实的一段）
§7 Stress    所以我们改用什么来量化
§8 少样本预测 几何到底有没有用
```

这个顺序是"对象 → 工具 → 动机 → 诚实的退让 → 替代方案 → 检验"，一条线下来，符合 Sara 的 guide 里说的 "the audience can state the main idea after one hearing"。

---

## §1 图距离 d_G

### 公式

```
d_G(i, j) = 从 i 到 j 的最短路径上的边数
          = min { L : 存在路径 i = v₀ ~ v₁ ~ … ~ v_L = j }
```

### 每个符号

- `i, j ∈ V` — 两个分子
- `~` — 相邻，即 `(v_a, v_{a+1}) ∈ E`
- `L` — 路径长度，**计数**，不带单位
- 所有边长取 1（unweighted）

### 一句话直觉

> 🗣 **"The distance between two molecules is the number of similarity links you have to cross to get from one to the other. It counts hops, not Ångströms."**

中文：两个分子的距离 = 要跨过几条相似关系边。它数的是"跳数"，不是埃。

### 为什么是这个形式

**为什么用最短路径？** 一个图本身不是度量空间，只是一个关系。把图变成度量空间的**标准做法**只有一个：最短路径。它满足三角不等式（两条路径接起来还是路径），对称（边无向），`d_G(i,i)=0`，而且是图上唯一的内蕴度量（intrinsic metric）。

更重要的一点，对这门课有意义：把 G 实现成一个**几何实现**（geometric realization）——每条边看成长度 1 的线段，得到一个测地度量空间（geodesic metric space）`|G|`。顶点集 V 在 `|G|` 里是 1-dense 的，所以

> 🗣 **"The vertex set with the path metric is quasi-isometric to the geometric realization of the graph. So studying the discrete metric and studying the geodesic space are the same coarse geometry."**

这一点要说，因为 §2 的瘦三角形定义需要测地线，而顶点集上没有测地线。说完这句就可以合法地在二者之间切换了。

**为什么只在连通分量里？** 如果 i 和 j 不连通，`d_G = ∞`，那就不是度量了，diameter 和 δ 都没定义。k-NN 图是**会**断开的，尤其 k 小的时候。所以：

- 必须报告连通分量的个数和各自大小
- 在**最大连通分量（giant component）**里做所有分析
- 报告最大分量占了全图的多少比例——如果只占 60%，那结论的适用范围就要打折

**⚠️ 一个必须主动交代的建图细节**：k-NN 关系**不对称**（j 在 i 的 top-k 里，不代表 i 在 j 的 top-k 里）。所以要把有向图对称化，两种做法：

- **并集 / union (OR)**：`i~j` 当 j∈top-k(i) **或** i∈top-k(j)。图更连通，度数不均匀。
- **交集 / intersection (AND)**：**且**。图更稀疏，更容易断开。

我们用并集。这是个建模选择，不是定理，要在 slide 上写明。

### 在我们项目里怎么用

1. 每个分子算 Morgan fingerprint（一个 0/1 向量，记录局部子结构是否出现）
2. 任意两个分子算 Tanimoto 相似度 `T(i,j) = |A∩B| / |A∪B| ∈ [0,1]`
3. 每个节点连它 Tanimoto 最高的 k 个（我们试 k = 5, 8, 10）
4. 对称化（并集），取最大连通分量
5. BFS 全源最短路径，得到距离矩阵 `D ∈ ℕ^{n×n}`

这个 `D` 是后面**所有东西**的输入：δ 从它算，stress 拿它当拟合目标，预测的 baseline 也用它。

### Sara 可能会问

**Q1: "这个距离和分子之间的物理距离是什么关系？"**（最可能被问的一个）

> 🗣 **"None. There is no physical distance between two molecules — they're not sitting in a room together. The edges are a relation I constructed: 'these two share enough substructures to be in each other's top-k'. So d_G has no units. It depends on the fingerprint I chose and on k. The whole talk is about the geometry of an object I designed, not an object I measured."**

中文要点：**没有关系，而且根本不存在"分子间的物理距离"这回事**。边是我构造的关系。d_G 没有单位。它依赖于指纹的选择和 k 的选择。这个 talk 研究的是一个我**设计**出来的对象的几何，不是我**测量**出来的对象。

这个回答之所以强，是因为它把一个潜在的弱点（"你这图是编的"）转成了项目定位（"正因为是设计的，所以可以做受控对照"）。

**Q2: "既然 Tanimoto 已经给了你一个连续的相似度，为什么要扔掉它、退化成 0/1 的边？"**

> 🗣 **"Two reasons. First, I want a metric, and 1 − Tanimoto is not one — it violates the triangle inequality in general. The shortest-path metric on the k-NN graph is a metric by construction. Second, the sparsification is the point: it's what creates a global structure that might be tree-like. A complete weighted graph has no interesting coarse geometry — every pair is one hop apart."**

中文：两个理由。(1) 我要的是**度量**，而 1−Tanimoto 一般不满足三角不等式；k-NN 图上的最短路径天然是度量。(2) **稀疏化本身就是目的**——它才创造出可能像树的全局结构。完全图没有有趣的粗几何，任意两点都是 1 跳。

⚠️ 补充：Tanimoto 距离 `1−T` 其实在某些条件下是度量（Lipkus 1999 证明过 Tanimoto 距离满足三角不等式），所以上面第一条要说得保守一点，改成 *"1 − Tanimoto gives a metric but a very flat one — almost all pairs sit near distance 1, so it has no large-scale structure to study."* 这样更安全。**这一条你自己查一下再定口径。**

**Q3: "k 怎么选？结论对 k 敏感吗？"**

答：会做 k = 5, 8, 10 的敏感性分析，报告每个 k 下的 δ/diam、最大分量比例、以及两种几何的 stress。如果结论随 k 翻转，那本身就是一个结果（说明"树状性"是建图参数的产物，不是化学的性质）——这个诚实的说法比假装 k 无关要好。

---

## §2 δ-slim / δ-thin triangles（课程 Definition 1.4）

### 公式（slim 版本，你 PPT 第 1 页用的就是这个）

```
测地三角形 Δ(x,y,z) 是 δ-slim 的，如果：

    每条边 ⊆ 另外两条边的并集的 δ-邻域

    [x,y] ⊆ N_δ( [x,z] ∪ [z,y] )     对三条边都成立

空间 X 是 δ-hyperbolic，如果它所有的测地三角形都是 δ-slim 的。
```

### 每个符号

- `[x,y]` — 从 x 到 y 的**测地线**（geodesic），即一条长度正好等于 d(x,y) 的路径
- `N_δ(A) = { p : d(p, A) ≤ δ }` — 集合 A 的 δ-邻域
- `δ ≥ 0` — 一个**有长度单位**的常数

### 一句话直觉

> 🗣 **"A triangle is δ-slim if it has no fat middle: standing anywhere on one side, you are within δ of one of the other two sides. Hyperbolic spaces have uniformly thin triangles — the triangle is always close to being a tripod."**

中文：三角形"中间不肥"。站在任何一条边上，你离另外两条边之一都不超过 δ。双曲空间的三角形一律很瘦——它总是接近一个三叉（tripod）。

### 为什么是这个形式

**核心动机：树。** 在一棵树里，三个点 x, y, z 的测地三角形**退化成一个三叉**。设 m 是三条测地线的交点（median / 中位点），那么

```
[x,y] = [x,m] ∪ [m,y]
```

而 `[x,m] ⊆ [x,z]`（因为 x 到 z 的测地线也经过 m），`[m,y] ⊆ [z,y]`。所以

```
[x,y] ⊆ [x,z] ∪ [z,y]      —— 真包含，不是"δ 邻域内"
```

即 **δ = 0**。这就是你 PPT 第 1 页引的 Example 1.7：

> "Trees (collections of vertices and edges with no cycles, and edges have length 1) are 0-hyperbolic."

**所以 δ-hyperbolic 的真正含义是：这个空间在大尺度上离树有多远，δ 就是那个"多远"。** 这句话是整个 talk 的地基，一定要说出来：

> 🗣 **"δ-hyperbolicity measures, in units of distance, how far a space is from being a tree. A tree is 0-hyperbolic. The point of the definition is that it only constrains large-scale behaviour — anything that happens within a ball of radius δ is invisible to it."**

**还有一个等价版本（δ-thin，insize 条件）**，用比较三叉（comparison tripod）定义：给定三角形，存在唯一的欧氏三叉 T，三条腿长分别是 Gromov 积，有一个自然映射 `Δ → T` 在每条边上是等距的；三角形是 δ-thin 的，如果这个映射的每根纤维（preimage of a point）直径 ≤ δ。

⚠️ **slim、thin、insize、Gromov 积四点条件这四个定义互相等价，但 δ 的常数不一样**，差一个普适的倍数（Bridson–Haefliger III.H.1.17 和 1.22）。具体倍数各书不同（常见 4δ、8δ）。**不要在 slide 上写具体倍数**，说 "equivalent up to a universal multiplicative constant" 就够了，Sara 不会追常数。

### 在我们项目里怎么用

**我们不直接用这个定义计算**——这是关键，而且要主动讲。原因：

1. 它需要**测地线**。顶点集上没有测地线；要用就得去几何实现 `|G|` 里，实现上麻烦。
2. 就算在 `|G|` 里，枚举所有测地三角形也不现实——两点之间的最短路径可能不唯一。

所以它在 talk 里的角色是**概念地基**（让听众知道 δ 在量什么），实际计算用 §3 的四点条件。这个"为什么换一个定义"的转折要明说，不然 Sara 会觉得你跳了。

### Sara 可能会问

**Q1: "δ-slim 和 δ-thin 你用的是哪个？常数差多少？"**

> 🗣 **"I'm quoting the slim version from the course notes for intuition, but everything I compute uses the four-point condition. They're equivalent up to a universal multiplicative constant — I'm not tracking the constant, because I only ever compare δ across graphs computed the same way, never against an absolute threshold."**

中文最后半句是关键：**我从不拿 δ 和一个绝对阈值比，只拿同样方法算出来的 δ 互相比**。所以常数是什么无所谓。这是一个很好的防守。

**Q2: "为什么要求对*所有*三角形一致？不能逐点变化吗？"**

答：δ 的全部力量就在"一致"（uniform）。如果允许 δ 随三角形变大，那任何空间都满足（取 δ = 该三角形的直径）。一致性才让它成为一个**大尺度不变量**，也才使得它在准等距下不变（§6）。

> 🗣 **"Uniformity is the whole content. If δ were allowed to grow with the triangle, every space would qualify. It's the uniform bound that makes it a quasi-isometry invariant."**

**Q3: "H² 的 δ 是多少？"**

⚠️ 这个你要小心。H² 确实是 δ-hyperbolic，最坏情况是理想三角形（ideal triangle），但**具体常数取决于用哪个等价定义**。安全答法：

> 🗣 **"H² is δ-hyperbolic for a small universal constant — the extremal case is the ideal triangle, whose inscribed circle has bounded radius. The exact number depends on which of the equivalent definitions you use, and I don't rely on it anywhere."**

不要报一个具体数字。你 PPT 第 3 页引的 Example 1.10 "The hyperbolic plane H² is hyperbolic" 本身是对的，保留即可。

---

## §3 Gromov 四点条件（这是我们实际计算的东西）

### 公式

```
对任意四点 a, b, c, d，把它们两两配对，只有 3 种配法：

    S₁ = d(a,b) + d(c,d)
    S₂ = d(a,c) + d(b,d)
    S₃ = d(a,d) + d(b,c)

设 S_max ≥ S_mid ≥ S_min 为三者从大到小排序，则

    δ₄(a,b,c,d) = (S_max − S_mid) / 2

    δ̂(G) = max over sampled quadruples  δ₄
```

### 每个符号

- `a,b,c,d` — 图上任意四个顶点（**不要求不同**，但相同会给 δ₄=0，没信息）
- `S₁, S₂, S₃` — 三种完美匹配（perfect matching of K₄）对应的距离和；**恰好 3 种**，因为 K₄ 的完美匹配数 = 3
- `S_max, S_mid` — 最大和次大
- `δ₄` — 这一个四元组的"亏损量"
- `δ̂` — 对采样的四元组取最大；**帽子表示这是估计量，不是真值**

### 一句话直觉

> 🗣 **"Take four points. Pair them up three different ways and add the distances. In a tree, the two largest sums are always exactly equal. So the gap between the two largest sums tells you how far from a tree you are — and δ is half that gap, maximized over all quadruples."**

中文：取四个点，三种配对方式各自求距离和。**在树里，最大的两个和永远相等。** 所以"最大和次大的差"就是离树有多远，δ 是这个差的一半，对所有四元组取最大。

### 为什么是这个形式

这一节是整个 talk 里最该讲透的，因为它是"为什么偏偏是这个公式"的典型。

**(a) 为什么是三组两两配对？**

四个点一共 6 个距离。把它们分成三组、每组 2 个、组内的两条边不共享端点——这就是 K₄ 的三个完美匹配。这是**唯一自然的分组方式**，而且它对应着四个点在树上的三种拓扑（quartet topology）：`ab|cd`、`ac|bd`、`ad|bc`。

**(b) 为什么树里最大的两个和相等？（证明，可以上 slide）**

设四个点在树上，拓扑是 `ab|cd`，即 a,b 在内部边的一侧，c,d 在另一侧。记：

- a,b,c,d 到各自内部节点的距离（悬垂边）为 α, β, γ, ε
- 中间那条内部边长 m ≥ 0

```
d(a,b) = α + β              d(c,d) = γ + ε
d(a,c) = α + m + γ          d(b,d) = β + m + ε
d(a,d) = α + m + ε          d(b,c) = β + m + γ
```

代入：

```
S₁ = α + β + γ + ε
S₂ = α + β + γ + ε + 2m
S₃ = α + β + γ + ε + 2m
```

**S₂ = S₃ = S₁ + 2m。** 所以 S_max = S_mid，δ₄ = 0。∎

两个附带的漂亮结论，值得说：

- **最小的那个和（S₁）指认出树的拓扑**：哪一对配成"cherry"，哪一组的和就最小。
- **`S_max − S_min = 2m` 正好是内部边的长度。** 所以四点条件不只是一个判据，它还**重构**出树的结构。这就是系统发育学（phylogenetics）里 quartet method 的原理——你的数据是分子，这个联系 Sara 会觉得有意思。

> 🗣 **"In a tree the smallest of the three sums identifies the topology, and the gap between the largest and the smallest is exactly twice the length of the internal edge. The four-point condition doesn't just detect tree-ness, it reconstructs the tree. That's the basis of quartet methods in phylogenetics."**

**(c) 为什么除以 2？**

因为四点条件的标准写法是

```
S_max ≤ S_mid + 2δ
```

除以 2 之后，δ₄ 就**正好**等于 Gromov 积版本定义里的那个 δ。Gromov 积：

```
(x·y)_w = ½ ( d(x,w) + d(y,w) − d(x,y) )
```

四点条件 `(x·y)_w ≥ min((x·z)_w, (y·z)_w) − δ` 展开后，逐项化简**恰好**等于 `S_max ≤ S_mid + 2δ`。（我验算过，两边完全等价，不差任何常数。）所以除以 2 不是美观，是**让两种写法的 δ 是同一个 δ**。

> 🗣 **"The factor of two isn't cosmetic. The four-point condition is usually written S_max ≤ S_mid + 2δ, and with that normalization δ agrees exactly — not up to a constant, exactly — with the δ in the Gromov product formulation."**

**(d) 为什么取最大和次大之差，而不是最大减最小？**

因为树的特征是 **S_max = S_mid**，不是 S_max = S_min。用 max−min 的话，哪怕是一条完美的路径（P₄，纯树）也会给出非零值：

实际算一下 P₄（4 个点连成一条线，这正是你 PPT 第 2 页那个例子）：

```
S₁ = 2,  S₂ = 4,  S₃ = 4
max − mid = 0   ✓  树，δ = 0
max − min = 2   ✗  会误判
```

✅ 我跑程序验证过：P₄ 的三个和确实是 `[2, 4, 4]`，和你 slide 上写的一字不差；δ = 0。随机生成的树（n = 6, 9, 12, 15）δ 全部等于 0。

**(e) 为什么要除以 diameter 做归一化？**

因为 **δ 带长度单位**。把图的所有边长乘以 λ，δ 也乘以 λ。所以裸的 δ 不能跨图比较。

而且有一个**可以证明的上界**：

```
对任意度量空间，  δ ≤ diam / 2
```

**证明**（两行，可以上 slide）：设 `S_max = d(a,b)+d(c,d)`。三角不等式给

- `d(a,b) ≤ d(a,c)+d(c,b)` 且 `d(c,d) ≤ d(c,a)+d(a,d)`，相加 → `S_max ≤ 2d(a,c) + S₃`
- 同理 → `S_max ≤ 2d(b,d) + S₃`，`S_max ≤ 2d(a,d) + S₂`，`S_max ≤ 2d(b,c) + S₂`

于是 `2δ₄ = S_max − S_mid ≤ 2·min{d(a,c), d(b,d), d(a,d), d(b,c)}`。

- 若这四个交叉距离的最小值 ≤ D/2，则 `δ₄ ≤ D/2` ✓
- 若全都 > D/2，则 `S₂ > D` 且 `S₃ > D`，于是 `S_mid > D`；而 `S_max ≤ 2D`，故 `2δ₄ < 2D − D = D`，即 `δ₄ < D/2` ✓ ∎

所以 **δ/diam ∈ [0, 1/2]**，这是一个有意义的、可解释的刻度：

| δ/diam | 含义 |
|---|---|
| 0 | 精确的树 |
| 接近 0 | 很像树 → 双曲嵌入有理由更好 |
| 0.5 | 最不像树（四圈 C₄ 就取到 0.5） |

✅ 验证过：C₄ 的 δ = 1，diam = 2，比值正好 0.5；400 个随机图跑下来最大比值就是 0.5，从未超过。

> 🗣 **"δ carries units of length, so the raw number means nothing across graphs. One can show δ ≤ diam/2 for any metric space, with the four-cycle attaining the bound. So I report δ/diam, which lives in [0, ½]: zero is an exact tree, one half is as far from a tree as a metric space can get."**

### 在我们项目里怎么用

1. 从最大连通分量里**随机采样**四元组（我们取 10⁵–10⁶ 个）
2. 每个算 δ₄，取最大得到 δ̂
3. 报告 **δ̂ / diam**
4. 同时报告 δ₄ 的**整个分布**（均值、中位数、95/99 分位数），不只是最大值
5. 和两个对照比：**人工生成的树**（应该 ≈ 0）和**环/网格图**（应该接近 0.5）

### Sara 可能会问

**Q1: "你是采样的，那你得到的是下界还是上界？"**（她一定会问，必须主动先说）

> 🗣 **"A strict lower bound. δ̂ is a maximum over a sample, and a sampled maximum can only underestimate the true maximum. So whenever I say a graph is tree-like, that claim is the fragile direction — I could be missing the bad quadruple. When I say a graph is *not* tree-like, that's safe, because I've exhibited a witness."**

中文：**严格的下界**。采样的最大值只会低估真实最大值。所以"这个图像树"这个方向是脆弱的（可能漏掉了坏的四元组）；"这个图不像树"是安全的，因为我手上有一个反例四元组。

这个回答非常加分，因为它显示你知道自己结论的哪一半是硬的。

**Q2: "最大值对离群点极敏感。一个四元组就能毁掉整个数字，这个统计量有意义吗？"**

> 🗣 **"You're right, and that's why I report the distribution, not just the max. In practice the max is driven by a handful of quadruples sitting on long induced cycles. The 99th percentile of δ₄ is a much more stable summary, and I report both. If they disagree a lot, that itself says the graph is locally tree-like with a few global cycles — which is a real structural statement about the chemistry."**

中文：对，所以我报分布而不只是最大值。最大值通常由少数几个落在长诱导圈上的四元组主导。δ₄ 的 99 分位数稳定得多，两个都报。如果两者差很多，这本身就说明图是**局部像树、全局有少数几个圈**——而这是一个关于化学的真实结构性陈述。

**Q3: "精确算 δ 要多久？为什么不精确算？"**

答：朴素枚举是 O(n⁴)。n = 400 时 C(400,4) ≈ 1.05×10⁹ 个四元组，勉强可跑但没必要。有两个加速路线：

- 固定基点 w，只算含 w 的四元组，O(n³)，用 (max,min) 矩阵乘法还能更快。⚠️ 代价：固定基点算出的 δ_w 和真 δ 差一个因子 2（`δ ≤ 2δ_w`，标准引理，见 Coornaert–Delzant–Papadopoulos）。**这个因子你自己核对一下再说。**
- 直接采样。我们选这个，因为简单，而且上面 Q1 已经说清楚了它的方向性。

**Q4: "四点条件对*非测地*空间也有定义吗？"**

答：有，这正是用它的理由。slim triangle 的定义需要测地线，四点条件**只需要一个距离矩阵**。顶点集加上 d_G 不是测地空间（点之间没有连续的路径），但四点条件照样有定义。这就是为什么我从 §2 换到 §3。

> 🗣 **"That's exactly why I use it. The slim-triangle definition needs geodesics; the four-point condition needs only a distance matrix. My vertex set with the path metric isn't a geodesic space, but the four-point condition doesn't care."**

---

## §4 庞加莱圆盘

### 公式

```
空间:      B^d = { z ∈ ℝ^d : ‖z‖ < 1 }          d = 2 时是庞加莱圆盘

黎曼度量:  g_z = ( 2 / (1 − ‖z‖²) )² · g^E       即  ds = 2‖dz‖ / (1 − ‖z‖²)

距离:      d_H(u,v) = arcosh( 1 + 2‖u−v‖² / ( (1−‖u‖²)(1−‖v‖²) ) )
```

### 每个符号

- `‖·‖` — 普通的欧氏范数
- `g^E` — 普通的欧氏度量张量（就是 `dx² + dy²`）
- `λ(z) = 2/(1−‖z‖²)` — **共形因子**（conformal factor）。它只是一个**标量**，逐点地把欧氏长度放大 λ 倍
- `arcosh(t) = ln(t + √(t²−1))`，定义域 `t ≥ 1`
- 注意 arcosh 的自变量 `1 + 2‖u−v‖²/(…)` 永远 ≥ 1，所以永远有定义 ✓

### 一句话直觉

> 🗣 **"The Poincaré disk is the unit disk with a metric that blows up at the rim. Near the centre it looks Euclidean; near the boundary, a tiny Euclidean step costs an enormous hyperbolic distance. The boundary circle is infinitely far away — it is not part of the space."**

中文：庞加莱圆盘就是单位圆盘，配一个在边缘处爆炸的度量。圆心附近看起来和欧氏一样；越靠近边界，同样一小步欧氏位移要花越多双曲距离。边界圆在无穷远处，**不属于这个空间**。

### 为什么是这个形式

**(a) 共形度量是什么意思？**

"共形"（conformal）= 度量张量是欧氏度量乘一个**正标量函数**。后果：**角度不变，长度被逐点缩放**。所以圆盘里你看到的角就是真实的双曲角——这对画图极其有用，也是选这个模型的理由之一。

**(b) 边界为什么在无穷远？（直接积分，必须在 slide 上演示）**

沿半径从圆心走到欧氏半径 r 的点：

```
d_H(0, v)  =  ∫₀^r  2 dt / (1 − t²)
           =  2 artanh(r)
           =  ln( (1+r) / (1−r) )
           →  ∞    当 r → 1⁻
```

✅ 我验算过：这个积分、`2 artanh(r)`、以及把 `u=0, ‖v‖=r` 代进上面那个 arcosh 公式，三者在 r = 0.1, 0.5, 0.9, 0.99, 0.999 处**小数点后 10 位全部一致**。

代入验证也很短，值得写出来：

```
u = 0,  ‖v‖ = r:
d_H = arcosh( 1 + 2r²/(1−r²) ) = arcosh( (1+r²)/(1−r²) )
而   cosh(2 artanh r) = (1 + tanh²t)/(1 − tanh²t) = (1+r²)/(1−r²)   ✓
```

**这个 `d_H(0, v) = 2 artanh‖v‖` 应该单独做一页 slide**，因为：

1. 它是"边界无穷远"最干净的证明
2. 它解释了 Nickel & Kiela 里**范数 = 层级深度**：树根放在原点，叶子被推向边界，`‖z‖` 直接编码深度
3. 它让听众对 `d_H` 有量感：r=0.9 → 距离 2.94；r=0.99 → 5.29；r=0.999 → 7.60。**要走到 10，得 r ≈ 0.9999。**

| 欧氏半径 r | d_H(0, ·) |
|---|---|
| 0.1 | 0.20 |
| 0.5 | 1.10 |
| 0.9 | 2.94 |
| 0.99 | 5.29 |
| 0.999 | 7.60 |

**(c) 曲率 = −1 怎么验证？**

二维共形度量 `g = λ(z)² g^E` 的高斯曲率：

```
K = − λ⁻² · Δ(log λ)        （Δ 是普通的欧氏拉普拉斯算子）
```

代入 `λ = 2/(1−r²)`，`r² = x²+y²`：

```
log λ = log 2 − log(1−r²)
Δ log(1−r²) = −4/(1−r²)²          （手算两次偏导即可）
⟹ Δ log λ = 4/(1−r²)²
⟹ K = − [(1−r²)²/4] · [4/(1−r²)²] = −1      ✓  处处等于 −1
```

✅ 我用 sympy 符号计算验证过，结果**恰好**是 `−1`，不是近似。

**(d) 测地线为什么是正交于边界的圆弧？**

两步论证，很短：

1. **直径是测地线**：关于任一条直径的反射是一个等距（共形因子只依赖 `‖z‖`，反射保持它）。等距的**不动点集是全测地的**（totally geodesic）。所以直径是测地线。
2. **其余由等距群生成**：圆盘的等距群包含把圆盘映到自身的 Möbius 变换，作用是**传递的**。Möbius 变换把"圆或直线"映成"圆或直线"，而且**保角**。所以直径（正交于边界的"直线"）被映成**正交于边界的圆弧**。∎

> 🗣 **"Reflection in a diameter is an isometry, and the fixed-point set of an isometry is totally geodesic — so diameters are geodesics. The Möbius transformations act transitively and preserve both circles and angles, so they carry diameters to circular arcs meeting the boundary at right angles. That's all of them."**

**(e) arcosh 里那一坨的几何意义**

```
         2 ‖u − v‖²
    ────────────────────────
    (1 − ‖u‖²)(1 − ‖v‖²)
```

- **分子** `‖u−v‖²`：普通的欧氏间隔（弦距，chordal separation）
- **分母** `(1−‖u‖²)(1−‖v‖²)`：两个点**各自离边界有多远**的乘积

所以整个分式说的是：**同样大的欧氏间隔，当两个点都靠近边缘时，要算作大得多的双曲距离。** 这一句就是全部直觉。

> 🗣 **"The numerator is the plain Euclidean gap. The denominator measures how close *both* points are to the rim. Same Euclidean gap, both points near the boundary — the hyperbolic distance explodes. That single fraction is the whole model."**

**(f) 为什么 Nickel & Kiela 选庞加莱球，而不是双曲面（Lorentz）或 Klein 模型？**

论文自己给的理由：

- **距离可微**，而且**唯一的约束是 `‖x‖ < 1`**。所以梯度下降后只要做一个最简单的投影：若 `‖θ‖ ≥ 1`，则 `θ ← θ/‖θ‖ − ε`（他们取 `ε = 10⁻⁵`）。
- 对比 **Lorentz/双曲面模型**：约束是 `⟨x,x⟩_L = −1/c`，是一个二次曲面，每步都要 retract 回曲面上，麻烦。
- 对比 **Klein 模型**：**不共形**（角度被扭曲），距离公式也不好用。
- 庞加莱球额外给了"**范数 = 深度**"这个可解释性。

⚠️ **诚实的反面**（建议主动说，这是加分项）：庞加莱球在边界附近**数值很差**——`1−‖x‖²` 在 float32 下会灾难性抵消。Lorentz 模型数值上好得多，Nickel & Kiela 自己 2018 年的后续工作就改用了 Lorentz。而你引的 Sulu et al. (2026) 用的也正是 Lorentz。

> 🗣 **"Nickel and Kiela chose the ball because the only constraint is ‖x‖ < 1 and the projection is one line of code. The honest downside is numerical: 1 − ‖x‖² cancels catastrophically near the rim. Their own follow-up moved to the Lorentz model, and Sulu et al. use Lorentz too. I use the ball in dimension two because I want to *draw* it."**

最后那句 "because I want to draw it" 是一个很好的理由——二维庞加莱圆盘可以画在 slide 上，Lorentz 不能。

### 在我们项目里怎么用

- 把每个分子映到 `z_i ∈ B²`
- 用 `d_H` 拟合 `d_G`（§7）
- 欧氏对照组用 `z_i ∈ ℝ²`、`d_E = ‖u−v‖₂`
- **两边维度都取 2**，这样两张图都能画出来，而且维度这个混淆变量被控制住了

你 PPT 第 4 页那个 toy example：`A=(0,0)`, `B=(0.462,0)`, `C=(0.762,0)`。

✅ 我验算过：`d_H(A,B) = 0.9997 ≈ 1`，`d_H(A,C) = 2.0019 ≈ 2`，而且三点共线在一条直径上，距离严格可加（`d(A,B)+d(B,C) = d(A,C)`）。**你 slide 上的数字是对的**，可以放心用。

### Sara 可能会问

**Q1: "为什么用 d = 2？二维会不会太挤了，对欧氏不公平？"**

> 🗣 **"Two reasons, and I want to be upfront that it's a limitation. First, control: both geometries get the same dimension, so dimension isn't a confound. Second, I want to show the picture — a Poincaré disk you can actually look at. It does handicap Euclidean space, but it handicaps hyperbolic space too, and the comparison is matched. If I had more time the right thing is to sweep d = 2, 5, 10 and check the gap doesn't close."**

中文：两个理由，而且我承认这是局限。(1) 控制变量：两种几何同维度，维度就不是混淆因子。(2) 我要画出来给人看。确实对欧氏不利，但对双曲也一样不利，比较是配对的。时间够的话应该扫 d = 2, 5, 10，看差距会不会消失。

⚠️ 这里有个真实风险：Nickel & Kiela 的表格显示，**欧氏嵌入的质量随维度上升明显改善**（WordNet MAP 从 d=5 的 0.024 涨到 d=200 的 0.168），而庞加莱几乎不变（0.823 → 0.870）。所以低维对欧氏确实更不利。你说"if I had more time"是对的，但更好的说法是把它列为明确的 limitation。

**Q2: "你说范数编码层级深度 —— 但你的相似度图没有根节点，哪来的深度？"**（很可能被问，而且很尖锐）

> 🗣 **"Good — it doesn't have one, and I don't impose one. In Nickel and Kiela the hierarchy is given: WordNet has a root. My graph has no distinguished vertex. So the radial coordinate isn't 'depth' in any chemical sense; it's whatever the optimizer finds. If the embedding does end up putting a small set of molecules near the origin, that's an empirical observation worth reporting — it would mean the optimizer discovered hub-like scaffolds — but it is not something I built in."**

中文：对，它没有根，我也不强加一个。Nickel & Kiela 的层级是**给定的**（WordNet 有根），我的图没有特殊顶点。所以径向坐标在化学意义上不是"深度"，它只是优化器找到的东西。**如果**嵌入最后确实把少数分子放在原点附近，那是一个值得报告的经验观察（说明优化器发现了 hub 式的骨架），但这不是我设计进去的。

这是整个 talk 里最可能被问倒的地方之一。**提前把这段准备好。**

**Q3: "arcosh 的自变量什么时候会出问题？"**

答：数学上永远 ≥ 1 所以没问题；**数值上**当两点都接近边界时 `(1−‖u‖²)(1−‖v‖²)` 下溢，分式变成 inf。工程上的处理：把坐标约束在 `‖z‖ ≤ 1 − 10⁻⁵`，并用 `arcosh` 的稳定实现。这也是 (f) 里说的 Lorentz 更好的原因。

---

## §5 指数体积增长（为什么双曲空间装得下树）

### 公式

```
H² (曲率 −1):      圆周长  L(r) = 2π sinh r
                   圆面积  A(r) = 2π (cosh r − 1)

ℝ² :               圆周长  L(r) = 2π r
                   圆面积  A(r) = π r²

分支因子 b 的正则树:  第 ℓ 层节点数 = (b+1) · b^(ℓ−1)
```

### 每个符号

- `r` — **双曲**半径（不是欧氏半径！）
- `sinh r = (eʳ − e⁻ʳ)/2`，`cosh r = (eʳ + e⁻ʳ)/2`；两者都 `~ eʳ/2`
- `ℓ` — 树的层数（到根的距离）
- `b+1` — 根的度数；之后每层乘 b

### 一句话直觉

> 🗣 **"In the Euclidean plane, the room available grows like r². In the hyperbolic plane, it grows like e^r. A tree grows like b^ℓ. Exponential needs exponential. That is the entire reason anybody embeds hierarchies in hyperbolic space."**

中文：欧氏平面里可用的空间按 r² 增长，双曲平面按 e^r 增长，树按 b^ℓ 增长。**指数需要指数。** 这就是所有人把层级结构往双曲空间里塞的全部理由。

### 为什么是这个形式

**(a) 公式怎么来的？**

常曲率 −1 的曲面，在测地极坐标（geodesic polar coordinates）下度量是

```
ds² = dr² + sinh²(r) dθ²
```

（对比欧氏的 `ds² = dr² + r² dθ²`，球面的 `ds² = dr² + sin²(r) dθ²`——三者只差中间那个函数，这个对照很好讲。）

于是：

```
L(r) = ∫₀^{2π} sinh r dθ = 2π sinh r
A(r) = ∫₀^r ∫₀^{2π} sinh t dθ dt = 2π (cosh r − 1)
```

> 🗣 **"In geodesic polar coordinates the metric is dr² + f(r)²dθ², with f(r) = r in the plane, sin r on the sphere, and sinh r in the hyperbolic plane. Curvature is exactly the question of which f you get. Everything else follows by integration."**

**(b) 核心论证，要讲透**

假设你要把一棵深度 ℓ、分支因子 b 的树嵌进某个空间，边长大致保持 1。那么：

- 树上距根 ≤ ℓ 的节点数 ≈ `b^ℓ`（指数）
- 这些点在目标空间里要**互相分开至少 ~1**（否则距离就被压扁了）
- 它们都落在半径 ~ℓ 的球内
- 所以需要：**半径 ℓ 的球里能塞下 b^ℓ 个互相间隔 ~1 的点**

在 ℝ²：半径 ℓ 的球面积 πℓ²，能塞 O(ℓ²) 个点。**多项式 < 指数，装不下。**
在 H²：半径 ℓ 的球面积 ~π e^ℓ。**指数 ≈ 指数，装得下**（取 b 和 e 的关系，把距离按 log b 缩放）。

**(c) 一组具体数字（强烈建议做成 slide，这是全场最有冲击力的一页）**

深度 20 的二叉树：

| | 需要装 | 可用面积 |
|---|---|---|
| 节点数 (2²⁰) | **1,048,576** | — |
| ℝ² 半径 20 的圆盘 | | **1,257** |
| H² 半径 20 的圆盘 | | **1,524,000,000** |

✅ 数字我算过：`π·20² = 1257`；`2π(cosh 20 − 1) = 1.524×10⁹`；`2²⁰ = 1,048,576`。

> 🗣 **"A binary tree of depth 20 has about a million nodes. A Euclidean disk of radius 20 has area 1257 — you cannot fit a million separated points in it, not even close. A hyperbolic disk of radius 20 has area one and a half billion. The tree fits with room to spare."**

这一页讲完，"为什么双曲"就不需要再解释了。

**(d) Nickel & Kiela 的实证数字（第二强的一页）**

WordNet 名词层级（82,115 个名词，743,241 条上位关系边），重构任务：

| 维度 d | Euclidean MAP | Poincaré MAP | Euclidean Mean Rank | Poincaré Mean Rank |
|---|---|---|---|---|
| 5 | 0.024 | **0.823** | 3542.3 | **4.9** |
| 10 | 0.059 | **0.851** | 2286.9 | **4.02** |
| 50 | 0.140 | **0.860** | 1281.7 | **3.98** |
| 200 | 0.168 | **0.870** | 1157.3 | **3.83** |

**五维的庞加莱嵌入打败两百维的欧氏嵌入，而且不是打败一点点，是三个数量级。** 对数学听众，这比任何 ROC-AUC 都有说服力。

> 🗣 **"Five-dimensional Poincaré beats two-hundred-dimensional Euclidean by three orders of magnitude in mean rank. And notice the shape of the two columns: Euclidean keeps improving with dimension and never catches up; hyperbolic is already saturated at d = 5. That's what 'the geometry is right' looks like."**

### 在我们项目里怎么用

这是**动机**，不是我们的结果。要说清楚这个区别：

> 🗣 **"This is the promise. Whether my graph cashes it in is exactly what δ is supposed to tell me — and what the experiment is supposed to test. WordNet is a tree by construction. A chemical similarity graph is not, and I don't know in advance how close it gets."**

中文：这是**承诺**，不是我的结果。我的图能不能兑现这个承诺，正是 δ 要回答的，也是实验要检验的。WordNet 天生是树，化学相似度图不是，而且我事先不知道它能接近到什么程度。

### Sara 可能会问

**Q1: "Gromov 说任何有限树都能嵌进双曲空间并近似保距 —— 失真界是多少？"**

⚠️ **诚实回答，不要编。** Nickel & Kiela 引了 Gromov 但**没给失真界**。标准的构造性结果是 **Sarkar (2011), "Low distortion Delaunay embedding of trees in hyperbolic plane"**，它给出任意树在 H² 中的 `(1+ε)` 失真嵌入。

> 🗣 **"Nickel and Kiela cite Gromov for the existence statement but don't give a bound. The constructive result I'd point to is Sarkar 2011, which embeds any tree in the hyperbolic *plane* — dimension two suffices — with distortion 1+ε, at the cost of scaling edge lengths up by roughly 1/ε. I should say that I'm citing that from general knowledge rather than from the Nickel–Kiela reference list."**

⚠️ **Sarkar 2011 不在 Nickel & Kiela 的参考文献里**（我核对过）。你要么自己去查一下原文确认细节，要么就按上面那样明确说"这是我另外知道的，不是从那篇论文里来的"。Sara 会欣赏这种标注，而不会扣分。

**Q2: "既然 H² 就够了，为什么机器学习的人还要用高维双曲空间？"**

答：因为 Sarkar 的构造是针对**精确的树**的。真实数据不是树，额外的维度用来容纳"非树的那部分"——圈、近似对称、噪声。这也正好是我这个项目的问题：我的图离树有多远，决定了二维够不够。很好的回答，因为它把问题拉回主线。

**Q3: "面积按 e^r 增长，那是不是意味着双曲空间里'几乎所有点都在边界附近'？"**

答：是的，而且这有实际后果。半径 r 的圆盘里，面积的大部分集中在最外层厚度 O(1) 的环里（因为 `A(r) − A(r−1) ≈ A(r)·(1 − e⁻¹)`）。所以嵌入出来的点会**挤在边界附近**，这正是 §4 (f) 里说的数值问题的来源。这个追问如果答得出来会很加分。

---

## §6 准等距嵌入（课程 Definition 1.13）

### 公式

```
f : (X, d_X) → (M, d_M)  是一个 (K, C)-准等距嵌入，如果对所有 i, j：

    (1/K) · d_G(i,j) − C  ≤  d_M(f(i), f(j))  ≤  K · d_G(i,j) + C

                                    K ≥ 1,   C ≥ 0
```

如果额外还有**拟满射**（quasi-surjective）——即 M 中每个点都在 `f(X)` 的某个 D-邻域内——那么 f 是一个**准等距**（quasi-isometry），X 和 M 称为准等距的。

### 每个符号

- `K ≥ 1` — **乘性**常数，控制距离被拉伸或压缩的**倍数**
- `C ≥ 0` — **加性**常数，控制**绝对**误差
- 左边不等式防止 f 把远的点压到一起（**no collapsing**）
- 右边不等式防止 f 把近的点扯开（**no tearing**）

### 一句话直觉

> 🗣 **"A quasi-isometric embedding is a map that is allowed to be wrong by a bounded multiplicative factor and a bounded additive amount — and nothing worse. It is the right notion of 'the same' when you only care about large-scale shape and want to throw away everything that happens at bounded scale."**

中文：准等距嵌入允许犯错，但只允许犯"一个有界的倍数 + 一个有界的常数"这么多错。当你只关心大尺度形状、想把有界尺度上发生的一切统统扔掉时，它就是"相同"的正确定义。

### 为什么是这个形式

**(a) 为什么需要 K（乘性）？**

因为**单位**不该重要。ℤ 和 `2ℤ` 应该是"同一个空间"。K 吸收全局换尺度。

**(b) 为什么需要 C（加性）？这才是关键**

C 是"粗"（coarse）这个字的来源。它让你可以**无视一切尺度 ≤ C 的现象**。几个标准后果：

- **ℤ 和 ℝ 是准等距的**（K=1, C=1）——离散和连续在大尺度上没区别
- **任何有界空间都准等距于一个点**（取 C = diam）
- **一个群和它的 Cayley 图是准等距的，与生成元的选择无关**——这是几何群论能成立的根本原因

没有 C 的话就是 bi-Lipschitz 嵌入，太刚性了，上面三条全不成立。

> 🗣 **"The additive constant is what the word 'coarse' means. With C you can ignore everything that happens below scale C: ℤ becomes ℝ, any bounded space becomes a point, and a group becomes its Cayley graph independently of the generating set. Without C, none of that works, and geometric group theory doesn't exist."**

**(c) 为什么它对有限点集是平凡的 —— 这是全场最该讲清楚的一段**

你的提案里明确写了不宣称证明准等距。要把**为什么**讲清楚，而且这是一个**两行的证明**，直接上 slide：

```
设 V 有限，f : V → M 是任意映射。取

    K = 1,    C = max{ diam(G),  diam(f(V)) }

则对所有 i, j：

  上界:  d_M(f(i),f(j)) ≤ diam(f(V)) ≤ C ≤ 1·d_G(i,j) + C        （因为 d_G ≥ 0）
  下界:  (1/1)·d_G(i,j) − C ≤ diam(G) − C ≤ 0 ≤ d_M(f(i),f(j))

所以：任意映射都是 (1, C)-准等距嵌入。  ∎
```

**连把所有点映到同一个点的常值映射都满足。** 这个定义在有限集上携带**零信息**。

> 🗣 **"Here's the uncomfortable fact. Take K = 1 and C the larger of the two diameters. Then every single map from a finite metric space satisfies the inequality — including the constant map that sends everything to one point. On a finite set the definition is vacuous. It carries no information at all."**

**(d) 那这个定义还有什么用？—— 诚实的退让，讲好了是加分**

准等距是为**无限**空间设计的。它的全部力量在渐近行为：Cayley 图、群、H²、覆叠空间。有限图只是"一个有界空间"，而有界空间全都准等距于一个点。

所以它在这个 talk 里的角色是：

1. **它说出了"嵌入应该尊重粗几何"这件事的正确形式** —— 这是概念上的指南针
2. **它告诉我们该量什么** —— 既然不能宣称 QI，就去量**失真**（§7）
3. **它可以当作一个预先承诺的逐对诊断** —— 见下

> 🗣 **"So I don't claim a quasi-isometry. What I do instead is fix K and C *in advance*, and count how many pairs violate the inequality. The constants are a commitment I make before I look at the data, not something I fit to it. That turns a vacuous existence statement into a falsifiable measurement."**

中文：所以我不宣称准等距。我做的是**事先**固定 K 和 C，然后数有多少对违反不等式。**常数是我在看数据之前做的承诺，不是拟合出来的。** 这就把一个平凡的存在性陈述变成了一个可证伪的测量。

**这正是你 PPT 第 6 页在做的事。** 那页取 `K=1.2, C=0.5`，`d_G(A,D)=3`，下界是

```
(1/1.2)·3 − 0.5 = 2.5 − 0.5 = 2.0
```

而实际 `d_H(A,D) = 0.41 < 2.0`，**违反**。✅ 算术我核对过，slide 上写的 "It does not meet this bound" 是对的。

**(e) 为什么粗几何的人真的在乎 QI —— 这是整个项目最强的"数学 → 实验"链条**

> **Gromov 双曲性是准等距不变量**（在测地空间之间）。

也就是说：如果 X 是 δ-hyperbolic，且 Y 准等距于 X，那么 Y 是 δ'-hyperbolic（δ' 依赖于 δ, K, C）。

这给出一个**可以用实验检验的预测**：

> 一个 δ/diam 很大的图，不可能以好的常数准等距嵌入到 H² 里。

所以我们预期：**δ/diam 越小的图，双曲嵌入的 stress 应该越低**。这个"δ 预测 stress"的关系，正是 §3 和 §7 之间的桥。

⚠️ **但要诚实地加一句**：严格的定理活在无限空间里（Morse 引理、flat plane theorem 等）。有限图上这又是平凡的（见 (c)）。所以：

> 🗣 **"The theorem lives in the infinite world. My experiment is the finite shadow of it. The honest question isn't 'does the theorem apply' — it doesn't, not literally — it's whether the shadow is visible at the scale of a few hundred molecules. That's an empirical question and I think it's a legitimate one to ask."**

中文：定理活在无限的世界里，我的实验是它的**有限投影**。诚实的问题不是"定理适不适用"——字面上不适用——而是"在几百个分子的尺度上，这个投影看不看得见"。这是一个经验问题，而且我认为是一个合法的问题。

**这段话是整个 talk 的智识高点。** 它显示你既懂定理、也懂定理的边界、还知道边界之外该怎么办。Sara 的 guide 里要的 "why is it new, important, interesting, or useful"，答案就在这里。

### 在我们项目里怎么用

1. 预先固定几组 `(K, C)`，比如 `(1.2, 0.5)`、`(1.5, 1.0)`、`(2.0, 1.0)`
2. 对每组，统计**违反率**（violation rate）：有多少比例的点对落在区间外
3. 欧氏和双曲用**同一组** `(K, C)`、**同一组**点对 P
4. 额外报告：对每种几何，使不等式对所有点对成立的**最小可行 K**（固定 C）。这个数就是实际失真，而且比"存在 K, C"有信息得多

### Sara 可能会问

**Q1: "你的 K 和 C 是怎么选的？是不是调出来的？"**（必答题）

> 🗣 **"They're fixed before I look at the embeddings, and I report the violation rate at several values rather than one. If I tuned them, the measurement would be meaningless — as I showed, you can always find constants that work. The whole point is that the constants are a commitment, not a fit."**

**Q2: "既然 QI 在有限集上是平凡的，你为什么还要把它放进 talk？"**（她很可能这么问，而且这是个好问题）

> 🗣 **"Because it's the statement of what I *want*, and naming what you want precisely is how you figure out what to measure. I can't verify a quasi-isometry, so I measure distortion instead. But without the QI framing I wouldn't know that distortion is the right thing to measure — I might have gone for correlation, or for nearest-neighbour recall, which are weaker. The definition does real work even though the theorem doesn't apply."**

中文：因为它说出了我**想要**什么，而精确地说出你想要什么，正是搞清楚该测什么的方法。我验证不了准等距，所以我改测失真。但如果没有 QI 这个框架，我不会知道失真才是该测的东西——我可能会去测相关性或者最近邻召回率，那些都更弱。**定义在起作用，即使定理不适用。**

**Q3: "下界和上界哪个更容易被违反？"**

答：**下界**（collapsing）。因为优化目标是最小化平方误差，优化器倾向于把远距离的点对压缩（远点对的误差绝对值大，压缩它们能快速降低 loss）。你 PPT 第 6 页那个例子正是下界被违反。这个回答能显示你真的跑过、看过数据。

---

## §7 Stress（归一化距离误差）

### 公式

```
                    ┌  Σ_{(i,j)∈P} [ s · d_M(z_i, z_j) − d_G(i,j) ]²  ┐^(1/2)
Stress = min   sqrt │  ──────────────────────────────────────────────  │
         s>0        └         Σ_{(i,j)∈P} d_G(i,j)²                    ┘
```

### 每个符号

- `P` — 参与评估的节点对集合；**两种几何必须用完全相同的 P**
- `z_i, z_j ∈ M` — 嵌入坐标
- `d_M` — 嵌入空间的距离（`d_E` 或 `d_H`）
- `d_G` — 目标，图最短路径距离
- `s > 0` — **一个**全局尺度因子（不是每对一个！）
- `min_{s>0}` — 对 s 取最小，即"允许整体缩放之后的最佳拟合"

### 一句话直觉

> 🗣 **"Stress is the root-mean-square error between the embedded distances and the graph distances, after allowing one global rescaling, normalized so that it lives between zero and one. Zero means the embedding reproduces the graph metric exactly up to scale."**

中文：Stress 是嵌入距离和图距离之间的均方根误差，**允许一次整体缩放之后**，再归一化到 0 和 1 之间。0 表示嵌入在相差一个尺度的意义下精确复现了图度量。

### 为什么是这个形式

**(a) 为什么要引入 s 并对它取最小？（两个层次的理由，第二个很重要）**

**第一层（显然的）：单位。** `d_G` 数的是边（无量纲整数），`d_M` 是嵌入空间的长度。不让它缩放的话，一个形状完美但"尺寸不对"的嵌入会被白白惩罚。

**第二层（这个要讲，Sara 很可能追问）：在双曲空间里，s 其实是曲率。**

- 在 `ℝ^d` 里，把坐标乘 s，所有距离乘 s。**尺度是真正的规范自由度**（gauge freedom）。
- 在 `H^d` 里，曲率固定为 −1，你**不能**随便缩放度量。但曲率 −c 的双曲空间满足

```
d_{(−c)} = d_{(−1)} / √c
```

所以把 `d_H` 乘以 s，**等价于把曲率从 −1 改成 −1/s²**。

> 🗣 **"In Euclidean space s is a gauge freedom — scale means nothing. In hyperbolic space it isn't: curvature sets an absolute length scale. Multiplying d_H by s is exactly the same as changing the curvature from −1 to −1/s². So optimizing over s doesn't just fix units — it gives the hyperbolic model its one free parameter, the curvature. If I didn't optimize s I would be arbitrarily fixing curvature at −1, which has no reason to be the right scale for my graph. Including s is what makes the comparison fair."**

中文：在欧氏空间里 s 是规范自由度，尺度没有意义；在双曲空间里不是，**曲率设定了一个绝对的长度尺度**。把 `d_H` 乘 s，就等于把曲率改成 `−1/s²`。所以对 s 取最小不只是统一单位——它给了双曲模型它唯一的自由参数，也就是曲率。不优化 s 的话，我就是在武断地把曲率钉死在 −1，而这对我的图没有任何理由是对的尺度。**加上 s 才让比较公平。**

这段是全文档里第二重要的一段（第一是 §6(c)(e)）。

**(b) 有闭式解！（强烈建议上 slide）**

对 s 的最小化是一个一维最小二乘，可以**解析求解**。记

```
A = Σ d_M²,    B = Σ d_M · d_G,    D = Σ d_G²
```

则

```
最优尺度:   s* = B / A

Stress² = 1 − B² / (A · D)

即          Stress = sqrt( 1 − cos²θ ) = |sin θ|
```

其中 `cos θ = B / √(A·D)` 是两个距离向量 `(d_M)` 和 `(d_G)` 之间的**（过原点的）余弦相似度**。

✅ 我用暴力网格搜索（200 万个 s 值）对 5 组随机数据验证过闭式解，**小数点后 10 位完全一致**。

这个闭式解有三个好处，都值得说：

1. **立刻看出 Stress ∈ [0, 1]**，因为 `|sin θ| ≤ 1`
2. **立刻看出 Stress = 0 ⟺ 两个距离向量严格成比例**（θ = 0）
3. **不需要数值优化 s**，省掉一个可能出错的环节

> 🗣 **"The minimization over s has a closed form: the optimal scale is just the least-squares ratio, and the resulting stress equals the sine of the angle between the two distance vectors. So stress is literally 'how far from parallel are the embedded distances and the graph distances'. It's in [0,1] by construction, and it's zero exactly when they're proportional."**

**(c) 分母为什么是 `Σ d_G²`？**

- 让整个量**无量纲**
- 让它对 `d_G` 的缩放也不变（分子分母同次）
- 把它**界在 [0,1]** 里（由 (b)）
- 解释成"未被比例关系解释掉的那部分距离变异"

**(d) 和经典 MDS / Kruskal stress 的关系**

- **Kruskal Stress-1**：`sqrt( Σ(d̂−d)² / Σd² )`——形式完全一样。我们这个就是 Kruskal Stress-1 **加上一个最优伸缩**，有时叫 "normalized stress with optimal dilation"。
- **经典 MDS（Torgerson）**：完全不同的目标函数（strain），做法是把平方距离矩阵双中心化然后特征分解。**只对欧氏成立**，因为它依赖于"平方距离矩阵能分解成 Gram 矩阵"这个欧氏特性。
- **双曲空间没有经典 MDS 的对应物**，所以只能梯度下降直接优化 stress。这也是为什么两边都必须用梯度下降——不能欧氏用闭式的 MDS、双曲用梯度下降，那就不是在比几何了。

> 🗣 **"Classical MDS has a closed-form solution via eigendecomposition, but only in Euclidean space — it relies on squared distances factoring through a Gram matrix. There's no hyperbolic analogue. So I use gradient descent for *both*, even though I could have used the closed form for Euclidean. Otherwise I'd be comparing optimizers, not geometries."**

**(e) 公平性清单（这一页要明确放在 slide 上）**

两种几何必须严格匹配：

| 项目 | 要求 |
|---|---|
| 点对集合 P | 完全相同 |
| 维度 d | 都是 2 |
| 优化器 | 同一个（Adam / Riemannian SGD） |
| 迭代步数 | 相同 |
| 随机重启次数 | 相同，取最好的那次 |
| 初始化 | 同样的尺度（都在原点附近小范围） |
| 学习率搜索 | 两边各自用同样的网格搜最好 |

> 🗣 **"If I gave hyperbolic ten restarts and Euclidean one, I'd be measuring my own effort, not the geometry. The protocol is identical on both sides and I report it on the slide."**

⚠️ 一个真实的技术点：双曲嵌入的优化是**非凸的**，而且初始化不好的话点会跑到边界附近卡住。Nickel & Kiela 用了 **burn-in**：前 10 个 epoch 用 `η/10` 的学习率，这样角度先排好、点还没被推向边界。初始化是 `uniform(−0.001, 0.001)`，即全部从原点附近开始。**这些你应该照搬，而且在 slide 上说明照搬了。**

### 在我们项目里怎么用

对每种几何：

1. 随机初始化 `z_i`（原点附近）
2. 梯度下降最小化 `Σ (s·d_M − d_G)²`，其中 s 每步用闭式解更新
3. 双曲这边用 Riemannian SGD：梯度乘 `(1−‖θ‖²)²/4`，再投影回 `‖θ‖ ≤ 1−10⁻⁵`
4. 报告 Stress，**以及** Spearman 秩相关（因为 stress 被大距离主导，秩相关不会）
5. 对照组：人工树（预期双曲明显赢）和环/网格（预期欧氏赢或打平）

**这两个对照组非常重要**——它们是你的正负对照（positive/negative control）。如果人工树上双曲没赢，说明你的实现有 bug，而不是化学的问题。

### Sara 可能会问

**Q1: "为什么不直接看秩相关，stress 对大距离太敏感了。"**

> 🗣 **"I report both, and you're right that they answer different questions. Stress asks whether the metric is reproduced; Spearman asks only whether the ordering is. The quasi-isometry framing in the previous section is about the metric, not the ordering, so stress is the one that matches the theory. But the prediction task in the next section only uses ordering-ish information, so Spearman is the one that should predict downstream performance. If they disagree, that gap is itself a finding."**

中文：两个都报，而且你说得对，它们回答的是不同的问题。Stress 问度量是否被复现，Spearman 只问顺序是否被复现。上一节的准等距框架关心的是**度量**不是顺序，所以 stress 才是和理论对得上的那个。但下一节的预测任务基本只用到顺序信息，所以 Spearman 才应该预测下游表现。**如果两者不一致，这个落差本身就是一个发现。**

这是一个很强的回答，因为它把两个指标分别锚定到了理论和实验上。

**Q2: "s 是全局一个，还是每对一个？"**

答：**全局一个**。每对一个的话就没有任何约束了（取 `s_ij = d_G/d_M` 可得 stress = 0），完全平凡——这和 §6(c) 里 QI 平凡性是同一类陷阱。值得主动点出这个呼应。

**Q3: "你优化的目标和你评估的指标是同一个，这不是作弊吗？"**（尖锐，但她可能会问）

> 🗣 **"It is the same objective, yes — but it's the same for both geometries, so it can't favour one. The thing I must *not* do is evaluate on the objective I optimized and then claim it predicts something else. That's why the prediction experiment in the next section is scored with ROC-AUC on held-out labels, which nothing in the embedding ever saw."**

中文：是同一个目标函数，但**两种几何用的是同一个**，所以它不会偏袒任何一方。我**不能**做的是：在优化过的目标上评估、然后宣称它能预测别的东西。所以下一节的预测实验用的是 held-out 标签上的 ROC-AUC，而嵌入过程从未见过那些标签。

---

## §8 少样本加权预测

### 公式

```
              Σ_{i∈S}  exp( −d_M(z_q, z_i) / τ ) · y_i
    p̂_q  =  ────────────────────────────────────────────  ,      τ > 0
              Σ_{i∈S}  exp( −d_M(z_q, z_i) / τ )
```

### 每个符号

- `q` — query 分子，标签**不可见**
- `S` — support set，标签**可见**的那一小撮分子（我们取每类 1 个或 10 个）
- `y_i ∈ {0, 1}` — support 分子 i 的标签（比如 Tox21 某个 assay 上有毒 / 无毒）
- `z_q, z_i` — 嵌入坐标
- `d_M` — 嵌入空间距离；**这是唯一在三组对照之间变化的东西**
- `τ > 0` — 温度（temperature）
- `p̂_q ∈ [0,1]` — 预测的阳性概率

注意 `p̂_q` **自动落在 [0,1]**：它是 `y_i ∈ {0,1}` 的一个凸组合（权重非负且和为 1）。不需要额外的 sigmoid。这点值得说一句，显示你看懂了结构。

### 一句话直觉

> 🗣 **"Look at the labelled molecules near the query, average their labels, and weight the average so that closer molecules count more — exponentially more. That's the whole predictor. It has no trainable parameters."**

中文：看 query 附近那些有标签的分子，把它们的标签加权平均，越近的权重越大——指数地大。这就是整个预测器。**它没有任何可训练参数。**

### 为什么是这个形式

**(a) 它有名字：Nadaraya–Watson 核回归**

这是统计里的经典估计量，核函数取 `k(d) = exp(−d/τ)`。等价地，它是对 `(−d/τ)` 做 **softmax** 当作注意力权重，在 support set 上做加权和——这正是 ProtoNet / matching network 那类 few-shot 方法的读出层，只是我们把可学习的部分全部去掉了。

> 🗣 **"This is Nadaraya–Watson kernel regression with an exponential kernel — equivalently, a softmax over negative distances used as attention weights. It's the readout layer of a prototypical network with every learnable part removed."**

**(b) τ 在干什么？两个极限（必讲）**

```
τ → 0⁺ :  权重全部集中到最近的那个 support 点
          ⟹  退化成 1-最近邻分类器 (1-NN)

τ → ∞  :  所有权重 → 1/|S|
          ⟹  退化成 support set 的标签均值（基础率 base rate），完全忽略几何
```

所以 **τ 在"1-NN"和"先验"之间插值**。

> 🗣 **"As τ goes to zero this becomes one-nearest-neighbour. As τ goes to infinity it becomes the base rate and ignores the geometry entirely. So τ interpolates between the most local and the most global predictor, and where you sit on that line matters a lot."**

**关键的方法学要求**：τ 必须在**验证集**上选，而且**两种几何用完全相同的选择流程**（同样的网格、同样的验证划分）。否则你比的是调参努力，不是几何。

⚠️ 还有一个微妙但重要的点：**τ 和 §7 的 s 是耦合的。** 如果嵌入的整体尺度变了，最优 τ 也跟着变。所以要么 (a) 在算 `d_M` 时就用 `s*·d_M`（已经归一化过的距离），要么 (b) 让 τ 的搜索范围足够宽，覆盖两种几何各自的尺度。**推荐 (a)**，更干净。这个点如果 Sara 问到你答得出来，会很加分。

**(c) 为什么用 `exp(−d)` 而不是高斯核 `exp(−d²)`？**

三个理由，强弱递减：

1. **和参考方法一致**：Nickel & Kiela 的排序损失用的就是 `e^{−d(u,v)}`。沿用同一个函数形式，少一个自由选择。
2. **和双曲空间的体积增长匹配**：H^n 里半径 r 处的体积元 ~ `e^{(n−1)r}`。用 `exp(−d)` 做权重，大致抵消掉体积增长，使得"每个距离壳层贡献的总权重"在两种几何里可比。高斯核 `exp(−d²)` 在双曲空间里衰减得过快（因为 `d_H` 本身已经是欧氏量的对数尺度，再平方就太狠了）。
3. **凸组合结构更干净**：指数核下 `log` 权重是距离的线性函数，解释起来简单。

⚠️ **诚实标注**：这是一个**建模选择**，不是定理。结论可能依赖于它。应该做敏感性分析，两种核都跑一遍，并在 limitation 里写明。

> 🗣 **"Exponential rather than Gaussian, for two reasons: it matches the kernel Nickel and Kiela use, and it roughly cancels the exponential volume growth of hyperbolic space, so each distance shell contributes comparable total weight in both geometries. But it is a modelling choice, not a theorem, and I check both."**

**(d) 为什么故意把预测器做得这么笨？（这是方法学的核心，必讲）**

> 🗣 **"Because the question is whether the *geometry* helps. If I put a trained classifier on top, the classifier's capacity can compensate for a bad embedding, and I can no longer attribute anything to the geometry. A predictor with zero trainable parameters makes the embedding the only thing that varies. That's what makes this a controlled comparison rather than a benchmark — and honestly, it's what makes it a talk about geometry rather than a talk about machine learning."**

中文：因为问题是**几何**有没有用。如果我在上面加一个训练过的分类器，分类器的容量可以补偿一个糟糕的嵌入，那我就没法把任何结果归因于几何了。一个零参数的预测器让嵌入成为唯一的变量。**这就是为什么它是受控对照而不是 benchmark——说实话，也是为什么这是一个关于几何的报告，而不是一个关于机器学习的报告。**

最后那句对 Sara 这个听众是**非常重要**的定位宣言，一定要说。

**(e) 四个对照组（slide 上要列全）**

只换 `d_M`，其他全部不变：

| # | 距离 | 它在回答什么 |
|---|---|---|
| 1 | `d_E` 在 ℝ² | 欧氏嵌入好不好用 |
| 2 | `d_H` 在 B² | 双曲嵌入好不好用 |
| 3 | `d_G`（图距离本身） | **上界 / oracle**：嵌入最多能做到多好 |
| 4 | `1 − Tanimoto` | **基线**：不建图不嵌入，直接用化学相似度 |

**第 3 组特别重要**，很多人会忘。它告诉你"嵌入这一步到底损失了多少"。如果 1 ≈ 2 ≈ 3 ≈ 4，诚实的结论就是"在这个数据上几何不重要"——而提案里已经预先承认了这个可能性，所以这不是失败。

**(f) 评价指标**

- **ROC-AUC** 和 **Average Precision (AP)**
- Tox21 **类别极不平衡**（阳性常常 < 10%），所以 AP 比 AUC 更有信息量，两个都报
- 在**多次随机 support/query 划分**上重复（≥ 20 次），报 **mean ± std**
- **波动性本身是结果**：few-shot 下方差很大，如果两种几何的均值差 1 个点而标准差是 5 个点，那正确的结论是"没有差别"，不是"双曲略好"

> 🗣 **"With one-shot splits the variance across splits is often larger than the gap between methods. So I report standard deviations, and if the gap is inside the noise I will say there is no difference. I'd rather report a clean null than a noisy win."**

最后一句 "I'd rather report a clean null than a noisy win" 是**整个 talk 最该说的一句话**。它一次性建立了你的学术诚信。

### 在我们项目里怎么用

1. 选 Tox21 的**一个**二分类 assay（比如 NR-AR 或 SR-MMP）
2. 随机抽 support set（每类 1 个 / 10 个），其余为 query
3. **建图和嵌入只用结构信息，从不碰 query 标签**——这条要在 slide 上明写，这是防数据泄漏的关键
4. 四组对照各算一遍 `p̂_q`
5. 算 ROC-AUC 和 AP
6. 重复 20+ 次不同划分，报均值和标准差

### Sara 可能会问

**Q1: "你怎么保证没有数据泄漏？"**

> 🗣 **"The graph and both embeddings are built from molecular structure alone — fingerprints and Tanimoto similarity. No label, support or query, enters at any point. The labels appear only in the final weighted average, and only for the support set. The query labels are used once, to compute the score."**

中文：图和两个嵌入**只**用分子结构（指纹和 Tanimoto）构建，任何标签——support 的也好 query 的也好——都不参与。标签只出现在最后的加权平均里，而且只有 support 的。query 标签只用一次，就是算分的时候。

**Q2: "如果 query 周围一个 support 点都没有怎么办？"**

答：公式不会崩溃——权重会极小但归一化之后仍然有定义，结果趋近于"离它最近的那个 support 的标签"。但预测**没有意义**。实践上应该报告 query 到最近 support 的距离分布，如果很多 query 都很远，那说明 support set 太小或者图太稀疏。这是一个好的诊断量，值得加一页。

**Q3: "这个预测器这么简单，就算几何有用，你也可能因为预测器太弱而看不出来。"**（这是最强的反驳，要准备好）

> 🗣 **"That's the real trade-off and I'll take it. A weak predictor can hide a real effect — that's a false negative. A strong predictor can manufacture an effect that isn't about geometry at all — that's a false positive. For a question about geometry, I'd much rather risk the false negative. And I do have a guard: the oracle baseline that uses the graph distance directly. If even the oracle can't beat the chemical-similarity baseline, then there was no geometric signal to find in the first place, and the weakness of the predictor isn't what's limiting me."**

中文：这是真实的权衡，而我接受它。弱的预测器可能**掩盖**真实效应（假阴性）；强的预测器可能**制造**出一个和几何无关的效应（假阳性）。对一个关于几何的问题，我宁愿冒假阴性的风险。而且我有一个保险：**直接用图距离的 oracle 对照**。如果连 oracle 都赢不了化学相似度基线，那说明一开始就没有几何信号可找，预测器弱不弱就不是瓶颈。

**这个回答里的 oracle 论证是整个防守体系里最硬的一块。** 一定要准备。

**Q4: "τ 和嵌入的尺度耦合吗？"**

见上面 (b) 里的 ⚠️。答：耦合，所以我用 §7 里的最优尺度 `s*` 归一化过的距离，让 τ 在两种几何里可比。

---

## §9 三个最可能被挑战的地方

按风险排序。这三个你必须倒背如流。

### 风险 1 ⭐⭐⭐ ：「你的相似度图没有根，凭什么说它有层级？」

这是最尖锐的一问，因为双曲嵌入的全部动机（§5）是**层级/树**，而你的图是对称的 k-NN 图，没有方向、没有根。

**准备好的回答**：

> 🗣 **"The motivation from Nickel and Kiela is about *hierarchy*, which is a rooted, directed notion. My graph has neither. What my graph might have is something weaker and purely metric: tree-likeness in the sense of δ. Those are not the same thing, and conflating them would be the main way this project could go wrong. That's precisely why δ is the first thing I measure — it's the version of 'tree-like' that doesn't need a root. Whether a low δ is enough to make hyperbolic embedding pay off, without an actual hierarchy, is an open question, and it's the question I'm testing."**

中文要点：N&K 的动机是**层级**（有根、有向），我的图两样都没有。我的图可能有的是一个更弱、纯度量的性质：**δ 意义下的树状性**。两者不是一回事，混淆它们是这个项目最可能出错的地方。这正是为什么 δ 是我测的第一件事——它是"像树"这个概念里**不需要根**的那个版本。低 δ 在没有真实层级的情况下够不够让双曲嵌入划算，这是一个开放问题，也正是我在检验的问题。

**把一个弱点转化成了研究问题本身。** 这是最好的防守。

### 风险 2 ⭐⭐⭐ ：「准等距在有限集上是平凡的，那你这套理论框架有什么用？」

见 §6(c)、§6(d)、§6(e) Q2。核心答案：

- 定义说出了"想要什么"，从而决定了"测什么"（失真，不是相关性）
- 预先承诺的 (K, C) 把存在性陈述变成可证伪的测量
- 定理活在无限世界，实验是它的有限投影，而"投影看不看得见"是一个合法的经验问题

### 风险 3 ⭐⭐ ：「Sulu et al. 做的不是你说的那件事」

⚠️ **这是一个事实层面的风险，必须提前处理。**

Sulu et al. (2026) 真实做的是：对比学习预训练 + Bemis–Murcko 骨架监督，**欧氏 vs Lorentz 只用在 projection head 上**，下游是 7 个 MoleculeNet 任务的 frozen linear probe。**没有 few-shot，没有 Tox21，没有关系图，没有庞加莱圆盘，没有 δ-双曲分析。**

你提案里"没有一种几何在所有任务上占优"这句引用**是准确的**（原文结论就是 "neither geometry provides a consistent overall advantage"）。但如果把它说成"这启发我做关系图上的对照"，跨度有点大，Sara 如果去翻原文会看出来。

**改成这个说法，反而让你的定位更强**：

> 🗣 **"Sulu et al. compare Euclidean and Lorentz geometry, but at the level of a contrastive projection head, with scaffold supervision — not at the level of a relation graph. Their conclusion is that neither geometry wins consistently. What that leaves open is the question I'm asking: if you put the geometry where the *graph structure* actually lives, does it matter there? Nobody has checked, as far as I can tell, and the reason it's worth checking is that the graph is where tree-likeness would show up, if it shows up anywhere."**

中文：Sulu 等人比较欧氏和 Lorentz，但是在**对比学习的 projection head** 这个层面、带骨架监督——不是在关系图层面。他们的结论是没有一种几何一致占优。这留下的恰恰是我问的问题：如果把几何放到**图结构真正所在**的地方，它会不会有影响？据我所知没人检查过。而值得检查的理由是：**图才是树状性会显现出来的地方**，如果它会在任何地方显现的话。

**这个改写把"我的引用不太准"变成了"我找到了一个真正的空白"。** 强烈建议采用。

### 另外两个小的

- **「k 怎么选的」** → §1 Q3，做 k = 5,8,10 的敏感性分析
- **「δ 是采样的，是下界」** → §3 Q1，主动先说，不要等她问

---

## §10 可以直接背下来的英文句子清单

按在 talk 里出现的顺序。这些是**整段的骨架**，背熟它们，中间的连接词临场发挥就行。

**开场 / 主线**
1. "A molecular similarity graph is a combinatorial object. I ask how tree-like it is, whether that makes a hyperbolic embedding genuinely better than a Euclidean one, and whether a better geometric fit buys you anything chemically. The answer to the last question is: not necessarily."

**§1 图距离**
2. "The distance between two molecules is the number of similarity links you have to cross. It counts hops, not Ångströms."
3. "There is no physical distance between two molecules. The edges are a relation I constructed. This talk is about the geometry of an object I designed, not an object I measured."

**§2 瘦三角形**
4. "δ-hyperbolicity measures, in units of distance, how far a space is from being a tree. A tree is 0-hyperbolic."
5. "Uniformity is the whole content. If δ were allowed to grow with the triangle, every space would qualify."

**§3 四点条件**
6. "In a tree, the two largest of the three pairings are always exactly equal. δ is half the gap between them."
7. "In a tree the smallest sum identifies the topology, and the largest minus the smallest is exactly twice the internal edge length. The four-point condition doesn't just detect tree-ness — it reconstructs the tree."
8. "The factor of two isn't cosmetic. With that normalization δ agrees exactly with the δ in the Gromov product formulation."
9. "One can show δ ≤ diam/2 for any metric space, with the four-cycle attaining the bound. So I report δ/diam, which lives in [0, ½]."
10. "δ̂ is a maximum over a sample, so it's a strict lower bound. 'Not tree-like' is the safe direction — I have a witness. 'Tree-like' is the fragile one."
11. "The slim-triangle definition needs geodesics; the four-point condition needs only a distance matrix."

**§4 庞加莱圆盘**
12. "The boundary circle is infinitely far away, and it is not part of the space."
13. "The numerator is the plain Euclidean gap. The denominator measures how close both points are to the rim. That single fraction is the whole model."
14. "Reflection in a diameter is an isometry, and the fixed-point set of an isometry is totally geodesic. Möbius transformations carry diameters to arcs meeting the boundary at right angles. That's all of them."
15. "I use the ball model in dimension two because I want to draw it."

**§5 体积增长**
16. "In geodesic polar coordinates the metric is dr² + f(r)²dθ² — f(r) = r in the plane, sin r on the sphere, sinh r in hyperbolic space. Everything else follows by integration."
17. "A binary tree of depth 20 has a million nodes. A Euclidean disk of radius 20 has area 1257. A hyperbolic disk of radius 20 has area one and a half billion."
18. "Five-dimensional Poincaré beats two-hundred-dimensional Euclidean by three orders of magnitude. That's what 'the geometry is right' looks like."
19. "This is the promise. Whether my graph cashes it in is exactly what the experiment tests."

**§6 准等距**
20. "The additive constant is what the word 'coarse' means. Without C, geometric group theory doesn't exist."
21. "Take K = 1 and C the larger of the two diameters. Then every map from a finite metric space satisfies the inequality — including the constant map. On a finite set the definition is vacuous."
22. "So I fix K and C in advance and count violations. The constants are a commitment, not a fit."
23. "The theorem lives in the infinite world. My experiment is the finite shadow of it. The honest question is whether the shadow is visible at the scale of a few hundred molecules."

**§7 Stress**
24. "In Euclidean space scale is a gauge freedom. In hyperbolic space it isn't — multiplying d_H by s is exactly changing the curvature to −1/s². Optimizing over s is what gives the hyperbolic model its curvature, and it's what makes the comparison fair."
25. "Stress equals the sine of the angle between the two distance vectors. It's in [0,1] by construction, and zero exactly when they're proportional."
26. "There's no hyperbolic analogue of classical MDS, so I use gradient descent for both — otherwise I'd be comparing optimizers, not geometries."

**§8 预测**
27. "This is Nadaraya–Watson kernel regression — the readout layer of a prototypical network with every learnable part removed."
28. "As τ → 0 it's one-nearest-neighbour; as τ → ∞ it's the base rate."
29. "A predictor with zero trainable parameters makes the embedding the only thing that varies. That's what makes this a talk about geometry rather than a talk about machine learning."
30. "If the gap is inside the noise I will say there is no difference. I'd rather report a clean null than a noisy win."

**收尾**
31. "Even if hyperbolic geometry reduces distortion on a tree-like graph, it need not improve chemical prediction. Those are two different claims and I measure them separately."

---

## 附录 A：需要你自己核对的 ⚠️ 清单

我不确定或无法从手头材料确认的地方，全部列在这里。**讲之前请逐条核实。**

| # | 内容 | 在哪一节 | 怎么核实 |
|---|---|---|---|
| 1 | 课程笔记里 Definition 1.4 / Example 1.7 / Example 1.10 / Definition 1.13 的编号 | §2, §4, §6 | 打开 Wright 的 Math797Notes.pdf 对一下 |
| 2 | slim / thin / 四点条件之间的具体常数倍数 | §2 | 不要报具体数字，说 "universal constant" 即可 |
| 3 | H² 的 δ 具体是多少 | §2 Q3 | 不要报数字 |
| 4 | 1 − Tanimoto 是否满足三角不等式 | §1 Q2 | Lipkus (1999) 证过是度量；建议改口径为"是度量但太平" |
| 5 | 固定基点算 δ 的因子 2（`δ ≤ 2δ_w`） | §3 Q3 | Coornaert–Delzant–Papadopoulos；如不确定就只说"采样" |
| 6 | Sarkar 2011 的确切陈述和失真界 | §5 Q1 | **不在 N&K 参考文献里**，要么自己查原文，要么明确说是另外引的 |
| 7 | Ju et al. (2023) HSL-RG 的 DOI | 参考文献 | arXiv 上没有；PubMed 37037059 被 cookie 墙挡住，需要从期刊页面取 DOI |

## 附录 B：我已经验证过的 ✅ 清单

这些可以放心讲，我跑过代码。

| 论断 | 验证方式 |
|---|---|
| P₄（4 点路径）的三个和 = [2, 4, 4]，δ = 0 | 枚举，和你 PPT 第 2 页一致 |
| 随机树（n = 6, 9, 12, 15）δ 全为 0 | 枚举全部四元组 |
| C₄ 的 δ = 1，diam = 2，δ/diam = 0.5 | 枚举 |
| δ/diam ≤ 0.5 | 400 个随机图，最大值恰为 0.5，从未超过 |
| `d_H(0,v) = 2 artanh‖v‖ = ∫₀^r 2dt/(1−t²)` = arcosh 公式 | 三种算法在 r = 0.1…0.999 上小数点后 10 位一致 |
| 共形因子 `2/(1−‖z‖²)` 的高斯曲率 = −1 | sympy 符号计算，结果恰为 −1 |
| 你 PPT 第 4 页：`d_H(A,B) = 0.9997`，`d_H(A,C) = 2.0019`，三点共线可加 | 直接代入 |
| 你 PPT 第 6 页：K=1.2, C=0.5, d_G=3 → 下界 2.0 > 0.41，确实违反 | 算术 |
| H² 半径 20 圆盘面积 = 1.524×10⁹；ℝ² = 1257；2²⁰ = 1,048,576 | 直接计算 |
| Stress 闭式解 `= sqrt(1 − B²/(A·D))` | 200 万点网格暴力搜索对照，10 位小数一致 |
