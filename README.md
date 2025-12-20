# Yosys GTP Mapping：面向 `GTP_LUT6D` 的迭代式 FPGA Technology Mapping

本项目在 **Yosys** 基础上实现/集成面向竞赛基准的 **LUT 技术映射（technology mapping）** 流程，输出仅包含：
- 双输出 LUT：`GTP_LUT6D`
- 单输出 LUT（单输出 1~6 输入 LUT）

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

- 在 Yosys 流程内完成 mapping，并生成映射后网表（`<top>_syn.v`）
- 迭代式映射：通过多轮传播与选择在 **level（深度）** 与 **cost（代价）** 等指标间折中
- 双输出打包（packing）：将两个相关逻辑输出尽可能打包进同一个 `GTP_LUT6D`，以减少 LUT 数与 pin 数并改善综合 cost（以评分脚本统计为准）
- Cut 选择策略增强：对 `best_single_cut` 与 `best_dual_cut` 的选择方式进行改造，结合深度与面积/代价相关信息进行更稳定的决策

---

## 方法说明

### 1) 迭代式映射框架（Forward / Backward）

流程采用“前向 + 后向”遍历的迭代式框架：
- **Forward pass**：由输入到输出传播层级/时序信息（如 level / arrival），用于深度导向的 cut 选择
- **Backward pass**：由输出到输入传播代价敏感信息（如 area factor / criticality），用于代价导向的 cut 选择与双输出打包决策

该前后遍历框架沿袭经典 LUT 技术映射思路（如 *Heuristics for Area Minimization in LUT-Based FPGA Technology Mapping*）。

### 2) Cut 选择（single / dual）

- `K_single cut`：为单输出 LUT 选择候选 cut
- `K_dual cut`：为 `GTP_LUT6D` 的双输出（如 `O6/O5`）选择候选 cut，并考虑共享输入与可打包性

关键点：
- `best_single_cut` 与 `best_dual_cut`：综合深度与面积/代价因子，避免仅按单一指标导致的不稳定结果
- 迭代过程中持续更新选择结果，避免“最佳解未更新”引发重复生成与状态不一致

### 3) 双输出打包信息 `PackInfo`

通过 `GetPackInfo(cut, z, z5)` 统一生成打包信息，减少“双输出但实际只有一个有效输出”的分支处理复杂度。  
在 `conetoLUT` 阶段最多使用两次 `PackInfo info = GetPackInfo(cut, out1, out2)` 覆盖单/双输出映射，后续由 `emitLut6DFromInfo` 负责一致化地生成网表结构。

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

## 运行时发生什么（对应 `techlibs/pango/synth_pango.cc`）

以命令：

```bash
./yosys -p "read_verilog -lib pango_lib.v; synth_pango -input design_3.v"
```

为例，流程如下：

### A. `read_verilog -lib pango_lib.v`

- 将当前目录下的 `pango_lib.v` 作为库文件读入（通常包含 `GTP_LUT6D` 与单输出 LUT 定义）。

### B. 进入 `synth_pango -input design_3.v`

`synth_pango` 是 `ScriptPass`，默认从 `begin` 跑到结束（除非使用 `-run from:to` 限制区间）：

#### 1) `begin`

- 再次读取库（脚本内固定读取）：
  - Linux：`read_verilog -lib +/pango/pango_lib.v`
  - Windows：`read_verilog -lib ./techlibs/pango/pango_lib.v`
- 读取输入设计：
  - `read_verilog -icells design_3.v`
- 若指定 `-top <top>`，则执行：
  - `hierarchy -check -top <top>`

#### 2) 确定顶层模块

- 若未指定 `-top`，脚本使用 `design->top_module()` 自动识别 top，并将其作为 `top_module_name`。
- 若未找到 top，会报错：`No top module found.`

#### 3) `pango`

- 再次确认层次：
  - `hierarchy -check -top <top>`
- 执行映射主流程：
  - `MapperInit(top_module)`
  - `MapperMain(top_module)`

#### 4) `check`

- 映射合法性检查：
  - `check -mapped`

#### 5) `verilog`

- 导出综合网表：
  - `write_verilog -noexpr -noattr <top>_syn.v`

输出文件名由 top 决定。代码中使用 `top_module_name.c_str() + 1` 去掉 Yosys RTLIL 名字前的 `\` 前缀，例如 top 为 `\design_3`，输出为：
- `design_3_syn.v`

#### 6) `score`

- 前后对比评分/统计：
  - `score -before design_3.v -after <top>_syn.v`

---

## `synth_pango` 参数

- `-input <file.v>`：输入 Verilog（脚本内部用 `read_verilog -icells` 读取）
- `-top <top_name>`：指定顶层模块（可选；不指定则自动识别 top）
- `-interation <N>`：迭代轮数最小为 3（参数名拼写为 `interation`）
- `-run <from:to>`：限制脚本执行区间（label 范围）

示例：

```bash
./yosys -p "synth_pango -input design_3.v -top TOP -interation 6"
./yosys -p "synth_pango -input design_3.v -run pango:verilog"
```

---

## `mapper` 参数

- `-ilut`：启用内部 LUT 类型（`using_internel_lut_type = true`）
- `-interation <N>`：迭代轮数最小为 3（参数名拼写为 `interation`）

---

## 输出与评估

- 输出文件：`<top>_syn.v`
- 映射后网表目标为仅包含 `GTP_LUT6D` 与单输出 LUT（以库文件单元定义为准）
- 统计/评分：由 `score -before ... -after ...` 输出（如 cost、max_level、num_of_luts、num_of_pins 等），最终以竞赛官方脚本/口径为准

---
## 逻辑验证（以design_20.v为例）
```yosys
# ---------------------------------------------
# synthesis using synth_pango.cc 
read_verilog -icells design_20.v
hierarchy  -top design_20
flatten
design -save before_map

# using mapper to run MapperMain function
# could replaced by synth_pango script pass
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

## 参考

- *Heuristics for Area Minimization in LUT-Based FPGA Technology Mapping*
- *Dual-Output LUT Merging during FPGA Technology Mapping*
- Yosys Pass / ScriptPass 机制
