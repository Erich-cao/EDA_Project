# Yosys GTP Mapping：面向 `GTP_LUT6D` 的迭代式 FPGA Technology Mapping

本项目在 **Yosys** 基础上实现/集成面向竞赛基准的 **LUT 技术映射（technology mapping）** 流程，输出映射后网表仅包含：

- 双输出 LUT：`GTP_LUT6D`
- 单输出 LUT（1~6 输入 LUT）

竞赛入口：<https://eda.icisc.cn/index>

---

## 代码位置

综合脚本与 Pass 入口位于：

- `techlibs/pango/synth_pango.cc`

其中注册了两个主要 Pass：

- `synth_pango`：脚本式综合入口（读库/读设计/选择 top/调用 mapper/导出/评分）
- `mapper`：映射主入口（`MapperInit()` + `MapperMain()`）

---

## 功能概览

- 在 Yosys 流程内完成 LUT mapping，并生成映射后网表（`<top>_syn.v`）
- 迭代式映射：多轮传播与选择，在 **level（深度）** 与 **cost（评分代价）** 等指标间折中
- 双输出打包（packing）：尽可能将两个逻辑输出打包进同一个 `GTP_LUT6D`，以减少 LUT 数与 pin 数并改善 cost
- Cut 选择策略增强：对 `best_single_cut` / `best_dual_cut` 的选择进行稳定化（深度优先 + pin/代价辅助）
- **GlobalDualCutMapping v2（重点）**：按层（layer）批处理的多阶段 pairing，显著提高 LUT6D 利用率，降低 LUT/pin/cost

---

## 方法说明

### 1) 迭代式映射框架（Forward / Backward）

流程采用“前向 + 后向”遍历的迭代式框架：

- **Forward pass（PI→PO）**：传播层级/时序信息（如 `depth/arrival`），用于深度导向的 cut 选择
- **Backward pass（PO→PI）**：传播代价敏感信息（如 `area-flow` / fanout 估计），用于代价导向的 cut 选择与双输出打包

该前后遍历框架沿袭经典 LUT 技术映射思路（文献 1）。

### 2) Cut 枚举与选择（single / dual）

- `K_single cut`：为单输出 LUT 选择候选 cut
- `K_dual cut`：为 `GTP_LUT6D` 双输出选择候选 cut，并考虑共享输入与可打包性

实现要点（与最新代码一致）：

- `SelectedIsBetter(...)`：比较时 **优先双输出**，在深度接近时进一步按 **pins（cut 输入数）** 与 **area-flow** 打破平局  
  > 目的：在不牺牲时序（depth）的前提下，更贴合竞赛 cost（pins 权重往往很敏感）。
- `CutMerging(...)`：允许 intersection 为空的 cut 合并（不再强制“必须共享叶子”），最终可行性由 `CanPackLUT6D_Fast / GetPackInfo` 判定。  
  > 目的：扩大可配对空间，把“是否可共享变量/是否满足结构约束”的判定交给更准确的 pack 检查。

### 3) `PackInfo`：统一单/双输出发射接口

通过 `GetPackInfo(cut, z, z5)` 统一生成打包信息（单输出时 `z5` 为空/无效），随后由 `emitLut6DFromInfo` 完成一致化发射（生成 `GTP_LUT6D` 或单 LUT）。

---

## GlobalDualCutMapping v2（论文3思想的工程化落地）

**旧版**：逐点（cell-by-cell）从 PO 反推，围绕当前节点扫邻域 + 枚举邻域 cuts，贪心找配对。  
**新版（v2）**：按“同深度 layer”批处理，并用 **三段式（+回退）** 在一层内尽可能完成稳定的 pairing，再推进下一层。

### v2 的 4 个阶段（同一 layer 内执行）

对每个 layer（深度相同的一批节点），维护 `rem` 为尚未映射/尚未配对的节点集合：

#### PASS-1：Side-fanout / cone 内配对（高性价比优先吃掉）
- 对每个 `a ∈ rem`，取其 `best_single_cut` 及对应 cone（`cell2K_single_cuts[a][cut]`）
- 在 cone 中寻找同层候选 `b ∈ rem`，若 `CanPackLUT6D_Fast(cut, outa, outb)` 成立，则可用同一 cut 直接形成 LUT6D
- 将所有候选 `(a,b)` 按 `CutScore` 排序（双输出优先、深度优先、pins/af 次之），贪心落地、避免冲突

> 对齐论文3的“interconnection/side-fanout 驱动的第二输出选择”思想（文献 3）。

#### PASS-2：同层 identical-input merge（CutKey 分桶）
- 将 `best_single_cut` 转为 `CutKey`（对 ≤6 个输入 SigBit 排序并编码）
- 同 key 的节点进入同一 bucket，在 bucket 内两两尝试配对（可 pack 即落地）

> 这是论文3强调的“同层 cut 输入相同，可稳定合并为双输出”的关键收益点（文献 3）。

#### PASS-3：Runtime expansion（Top-K dual cuts 分桶配对）
- 对每个 `a ∈ rem`，从 `cell2K_dual_cuts[a]` 中按 depth/pins/af 选 Top-K（典型 K=24）
- 将这些 dual cuts 同样转成 `CutKey`，在桶内优先配对
- 这一步显著提高“原本 best_cut 不匹配”的节点的 LUT6D 命中率

> 对齐论文3的“runtime multi-output cut generation/expansion”精神（文献 3），但用“Top-K cut + bucket”实现，避免 BFS 枚举爆炸。

#### PASS-3b：邻域回退（仅对少量残余节点）
- 对仍在 `rem` 的少量节点，使用 `GetDownwardNeighbors()` 扫局部邻域，再进行 `CutMerging + CanPack` 尝试
- 由于大部分节点已在 PASS-1/2/3 被处理，这个最贵的搜索只作用在小集合上

### 为什么 v2 更稳？
- “同层批处理”减少了旧版逐点贪心的抢占效应（A 先处理把 B 抢走导致全局更差）
- “分桶”把大量无效比较变成哈希聚类（同输入/同 cutkey 的候选自然更可 pack）
- “Top-K 扩展”让可配对候选池更充分，但把枚举规模限制在常数 K

---

## 复杂度与可调参数

### 复杂度（直观对比）

- **旧版核心代价**：对每个节点 `v`，扫描邻域 `N(v)`，并枚举邻域节点的 dual cuts 数 `D(u)`  
  近似：`Σ_v Σ_{u∈N(v)} O(D(u))`（邻域大、D 多时开销波动明显）

- **新版（v2）新增代价**：同层 cone 扫描、CutKey 分桶、Top-K dual cuts 选择  
  近似：每层 `O(Σ_a |cone(a)|) + O(n) + O(Σ_a D(a))`，其中 Top-K 只保留 K 个候选用于后续配对（K 为常数）  
  最贵的“邻域×cuts”搜索被推迟为 **回退阶段**，且只在少量 rem 上触发 → 运行时更稳定

### 常用可调参数（在代码中通常是常量/局部变量）

- `TOPK_ENUM`：PASS-3 Top-K dual cuts 的 K（例如 16/24/32）
- `NEI_DEPTH`：回退邻域搜索深度上限（例如 6~10）
- `LAYER_EPS`：layer 分组深度容差（整数 depth 时可用很小阈值）

---

## 运行方式

### 1) 基本运行命令（外部先读库）

```bash
./yosys -p "read_verilog -lib pango_lib.v; synth_pango -input design.v"
```

### 2) 直接运行（由 `synth_pango` 内部读库）

```bash
./yosys -p "synth_pango -input design.v"
```

---

## 输出与评估

- 输出文件：`<top>_syn.v`
- 映射后网表目标为仅包含 `GTP_LUT6D` 与单输出 LUT（以库文件单元定义为准）
- 统计/评分：由 `score -before ... -after ...` 输出（如 cost、max_level、num_of_luts、num_of_pins 等）
- 最终以竞赛官方脚本/口径为准

---

## 最新实验结果（v2 / 已改 vs original）

> 注：design_207 的 pins 你曾输出两次；下表默认使用最后一次的 `810746`。

| design | cost（new / orig） | max_level（new / orig） | LUT（new / orig） | pins（new / orig） |
|---:|---:|---:|---:|---:|
| 1 | 90502 / 122177 | 21 / 21 | 3478 / 4688 | 19203 / 26073 |
| 3 | 377700 / 430820 | 4 / 4 | 21460 / 25460 | 120180 / 125300 |
| 9 | 25242 / 33315 | 7 / 6 | 1345 / 1871 | 7085 / 8992 |
| 15 | 549515 / 1171797 | 6 / 6 | 29496 / 66484 | 166067 / 307505 |
| 18 | 21288 / 31978 | 10 / 11 | 1033 / 1532 | 5793 / 8232 |
| 20 | 148879 / 233795 | 7 / 7 | 7740 / 12487 | 44389 / 65221 |
| 201 | 3684659 / 4907738 | 19 / 18 | 147375 / 200266 | 810847 / 1102684 |
| 207 | 2851662 / 3708542 | 6 / 5 | 158535 / 214781 | 810746 / 1023780 |

总体（以上 8 个设计汇总，使用 design_207 pins=810746）：
- cost：10,640,162 → 7,749,447（↓约 27.2%）
- LUT：527,569 → 370,462（↓约 29.8%）
- pins：2,667,787 → 1,984,310（↓约 25.6%）

---

## 逻辑验证（以 design_20.v 为例）

```yosys
# ---------------------------------------------
# synthesis using synth_pango.cc
read_verilog -icells design_20.v
hierarchy  -top design_20
flatten
design -save before_map

# using mapper to run MapperMain function
# could be replaced by synth_pango script pass
mapper
check -mapped
write_verilog  -noattr -noexpr demo_after_syn.v

# ---------------------------------------------
# using internal cell type to verify
# --------process gate -------
read_verilog -icells +/pango/pango_sim.v
hierarchy -top design_20
flatten
design -stash after_map

# --------process gold -------
design -load before_map
read_verilog -icells +/pango/pango_sim.v
hierarchy -top design_20
flatten
design -stash before_map

# ---------------build equiv netlist----------------
design -copy-from before_map  -as gold A:top
design -copy-from after_map -as gate A:top
read_verilog -lib -nooverwrite +/pango/pango_lib.v

equiv_make  -inames gold gate equiv
equiv_simple
#equiv_induct equiv
equiv_status -assert equiv
```

---

## 参考

- 文献 1：Heuristics for Area Minimization in LUT-Based FPGA Technology Mapping
- 文献 2：Dual-Output LUT Merging during FPGA Technology Mapping
- 文献 3：An Efficient Multi-Output LUT Mapping Technique for Field-Programmable Gate Arrays（论文3）
- Yosys Pass / ScriptPass 机制
