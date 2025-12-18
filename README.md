# Yosys GTP Mapping：面向 `GTP_LUT6D` 的迭代式 FPGA Technology Mapping

本项目在 **Yosys** 基础上实现/集成面向竞赛基准的 **LUT 技术映射（technology mapping）** 流程，输出仅包含：
- 双输出 LUT：`GTP_LUT6D`
- 单输出 LUT（单输出 1~6 输入 LUT）

竞赛入口：<https://eda.icisc.cn/index>

---

## 功能概览

- 在 Yosys 流程内完成 mapping，并生成 `design_*_syn.v`
- 迭代式映射：通过多轮传播与选择在 **level（深度）** 与 **cost（代价）** 等指标间折中
- 双输出打包（packing）：优先将两个相关逻辑输出打包进同一个 `GTP_LUT6D`，以减少 LUT 数与 pin 数并改善综合 cost（以官方脚本统计为准）
- Cut 选择策略增强：对 `best_single_cut` 与 `best_dual_cut` 的选择方式进行了改造，使其不再依赖单一指标，而是结合深度与面积/代价相关信息进行更稳定的决策

---

## 方法说明

### 1) 迭代式映射框架（Forward / Backward）
流程采用“前向 + 后向”遍历的迭代式框架：
- **Forward pass**：由输入到输出传播时序/层级信息（如 level / arrival），用于深度导向的 cut 选择
- **Backward pass**：由输出到输入传播代价敏感信息（如 area factor / criticality），用于代价导向的 cut 选择与双输出打包决策

该前后遍历框架沿袭经典 LUT 技术映射思路（如 *Heuristics for Area Minimization in LUT-Based FPGA Technology Mapping*）。

### 2) Cut 选择（single / dual）
- `K_single cut`：为单输出 LUT 选择候选 cut
- `K_dual cut`：为 `GTP_LUT6D` 的双输出（如 `O6/O5`）选择候选 cut，并考虑共享输入与可打包性

核心改动体现在：
- `best_single_cut` 与 `best_dual_cut` 的选择逻辑：综合考虑深度与面积/代价因子，减少仅按单一指标导致的不稳定结果
- 选择结果在迭代过程中保持一致更新，避免“最佳解未更新”引发重复生成与状态不一致

### 3) 双输出打包信息 `PackInfo`
通过 `GetPackInfo(cut, z, z5)` 统一生成打包信息，避免在综合时“双输出但实际只有一个有效输出”的分支处理复杂化。
在 `conetoLUT` 阶段最多使用两次 `PackInfo info = GetPackInfo(cut, out1, out2)` 即可覆盖单/双输出映射，后续由 `emitLut6DFromInfo` 负责一致化地生成网表结构。

---

## 运行方式

### 1) 基本运行命令
```bash
./yosys -p "read_verilog -lib pango_lib.v; synth_pango -input design_3.v"
