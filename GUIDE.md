# MD-RMCprofile 操作手册

[安装与部署](INSTALL.md) · [算法、公式和测试范围](README.md)

- **要看 MD 轨迹本身的中子 PDF**，使用 `--task simulate`。程序计算每一帧的原子对分布，再对各帧等权平均。
- **要精修实验 PDF**，使用 `--task fit`。程序从完整 MD 轨迹选择起始帧，交替精修晶格和离子位置，计算三个区间的 $R_w$，保存最佳构型并折回单胞。
- **要检查安装**，无参数启动只生成合成示例。在启动器后加 `--help` 可查看当前版本的全部参数。

## 1. 用有已知答案的示例练习

在安装目录打开 PowerShell。使用项目自己的 `.conda-env` 运行，已有 Conda 时也可先执行 `conda list --prefix .\.conda-env` 核对安装。下例将合成数据保存到一个新目录，便于复算。已有同名且非空的目录时请选择新名称。

```powershell
$root = (Get-Location).Path
$run = Join-Path $root 'run.bat'
& "$root\.conda-env\python.exe" "$root\demo.py" --out .\practice
if ($LASTEXITCODE -ne 0) { throw "请先检查示例日志" }
Set-Location .\practice
& $run --task simulate --engine python --dr 0.02 --support 12.7 --rmax 12 --out md_replay
& $run --task fit --engine python --dr 0.02 --support 12.7 --moves 300 --out fit_replay
```

Linux 端等价操作如下。

```sh
root="$PWD"
"$root/.conda-env/bin/python" "$root/demo.py" --out ./practice && cd ./practice || exit 1
sh "$root/run.sh" --task simulate --engine python --dr 0.02 --support 12.7 --rmax 12 --out md_replay
sh "$root/run.sh" --task fit --engine python --dr 0.02 --support 12.7 --moves 300 --out fit_replay
```

示例包含 8 个原子、2 帧、2 × 1 × 1 扩胞。第二帧有一个原子跨过周期边界。构造目标时使用第二帧的离子分数坐标，将单胞 $a$ 增大 1.5%，$b$ 减小 1.5%，$c$ 保持不变，显式枚举周期镜像统计原子对。示例程序核对模拟使用两帧、三段达标、轴长变化和导出的分数坐标。

| 验收项 | 预期结果 |
| --- | --- |
| `md_replay/summary.json` | `frames_used = 2`，`mean_histogram_verified = true` |
| `fit_replay/summary.json` | `converged = true`，`hard_constraints_verified = true` |
| `refined_cell_parameters` | 13.195、26.595、28 Å，三个角均为 90° |
| `fit_replay/fit.csv` | `Gobs_minus_Gcalc` 在数值精度内为零 |

合成目标和计算使用一致的 PDF 变换参数。此例验证程序执行和结果回读，不代表真实实验能达到相同残差。

## 2. 整理自己的输入

每个温度或独立测量建议使用单独的数据目录。项目安装目录保持不动。下列为默认文件名，其他名称用参数指定。

| 文件 | 要求 | 何时需要 |
| --- | --- | --- |
| `dump.xyz` | 周期性超胞轨迹，每帧完整，位置用 Å，按时间先后排列 | 模拟至少 1 帧，拟合至少 2 帧 |
| `model.xyz` | 同一超胞的初始构型，恰好 1 帧，确定原子身份与顺序 | 拟合必需，模拟时若存在就核验 |
| `POSCAR` | 未扩胞的 VASP 5/6 单胞，有元素名、数目和显式位置 | 拟合必需，普通 XYZ 使用 `--repeats` 时也需要 |
| `G.dat` | 实验中子约化 $G(r)$，两列或三列 | 拟合必需 |
| `nep.txt` | 适用元素、结构和温度范围的 NEP 势 | 自动拟合启用 `--nep` 时 |

### XYZ 与晶格

以下是扩展 XYZ 的一帧格式示例。`Lattice` 依次为三条行向量，`pos` 为笛卡尔坐标，`id` 在同一帧内唯一。下一帧重新从原子数开始。完整可运行的配套输入由第 1 节生成。

```text
2
Lattice="26 0 0 0 27 0 0 0 28" pbc="T T T" Properties=species:S:1:pos:R:3:id:I:1 Time=0
Cu 0.130 6.210 8.960 1
S  3.150 6.300 9.190 2
```

- `model.xyz` 与 `dump.xyz` 共同使用 ID 时按 ID 对齐。两者均无 ID 时按行对齐并核对元素。**同种元素之间调换行号无法从元素名发现**。导出轨迹前请固定原子顺序，或保留原始 ID。不能只给其中一个文件加 ID。
- 轨迹应为三维周期、同一固定晶格、同一成分。允许跨周期边界。每帧带晶格时程序会核对晶格，缺省时可继承模型晶格。变胞 NPT 数据应先明确物理处理方式，不能靠删除晶格头信息伪装成定胞数据。
- 单胞支持 Direct 或 Cartesian 以及 Selective dynamics 标记。先核对元素顺序与每种元素的坐标行数，晶格应与模型满足整数扩胞关系。所有 XYZ 都缺少晶格时，给出 `--unit POSCAR --repeats 4 4 4` 等实际对角扩胞倍数。非对角扩胞应提供完整晶格，由程序求整数矩阵。
- 为保证时间等权平均有意义，应选定平衡段并检查采样间隔。全轨迹模拟保持 `--stride 1`，拟合会使用输入的全部帧作为允许位置的来源。

### 实验谱和散射条件

`G.dat` 用空白分列，按 $r$ 严格递增。各列为 `r_A Gobs` 或 `r_A Gobs sigma`，单位依次为 Å、Å⁻²、Å⁻²。支持 `#` 注释，也支持首行点数、次行标题、随后数据行的 RMCProfile 格式。第三列一旦提供必须全部为正，只有加 `--use-sigma` 才按 $1/\sigma^2$ 加权。

1. 确认数据是 $G(r)=4\pi\rho_0r[g(r)-1]$。无量纲 $g(r)$、未归一化函数、X 射线 PDF 或含未处理磁散射的曲线不能直接等同于此处的中子核散射模型。
2. 覆盖 1–4 Å 和 1–10 Å，保留全部原始有效观测。全谱包括文件内所有行，含 1 Å 以下。不要为降低残差删除测量点、补零或给不同区间另调比例。
3. 从数据归约记录核对 $Q_{\min}$、$Q_{\max}$、窗函数、阻尼及同位素组成。默认值只是软件参数，不能替代实际测量条件。正算曲线会插值到观测网格，原始实验点不重采样。

## 3. 从数据目录运行

以下 Windows 例子假设程序与数据分开存放，请替换路径。`--out` 相对当前数据目录解析。重复计算时换一个输出名，程序会拒绝覆盖任何非空目录。

```powershell
$run = 'D:\Tools\MD-RMCprofile\run.bat'
Set-Location 'D:\Data\Sample-300K'
& $run --help
```

Linux 进入自己的数据目录，定义 `run="$HOME/MD-RMCprofile/run.sh"`，将下文的 `& $run` 替换为 `sh "$run"`。基础安装请显式使用 `--engine python`。大体系可按[部署指南](INSTALL.md)配置 `--engine numba` 或 `--engine rmcprofile`。

### 第一步，模拟完整 MD 轨迹

```powershell
& $run --task simulate --engine python --dump dump.xyz --stride 1 --out simulation
```

独立模拟只需含完整晶格的轨迹。当前目录若有 `model.xyz` 或 `POSCAR` 也会校验。查看 `simulation/summary.json`，确认 `frames_used` 与 `frames` 相等，`mean_histogram_verified` 为真。后者比较逐帧曲线的平均与平均原子对计数的正算结果。

- `G_sim.dat` 可直接作图，列为 $r$ 和平均 $G(r)$。
- `simulation.csv` 中 `G_mean`、`G_std` 为均值和帧间总体标准差。时间相关的相邻帧不能按独立样本估算均值误差。
- `g_neutron`、`g_number` 和 `partials.csv` 为未施加 $Q$ 窗的结构分布函数，与实验约化 $G(r)$ 的纵轴定义不同。

### 第二步，建立起点对照

```powershell
& $run --task fit --engine python --fixed-cell --moves 0 --out baseline
$LASTEXITCODE
```

此命令读取全轨迹，计算与模型周期位移均方根最小的**一帧**，形成初始对照。它与上一步的全帧平均是两个不同的量。若初始状态未达标，退出码为 3，仍可检查 `baseline/summary.json`。需要节省大轨迹读写时，可跳过此独立对照，直接查看正式拟合的 `initial_rw_percent`。

### 第三步，联合精修

下面显式列出默认控制参数。先按实验记录调整散射条件，使模拟和拟合的参数一致。

```powershell
& $run --task fit --engine python --strategy auto --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --qmin 0.45 --qmax 31.5 --window lorch --qdamp 0 --dr 0.005 --strain-limit 0.03 --lattice-rounds 6 --moves 50000 --patience 40 --targets 2 4 5 --seed 42 --out fit
$code = $LASTEXITCODE
```

程序按各自的真实三维分数坐标样本移动离子，交替搜索 $a,b,c$，默认固定夹角。完整三维坐标不能拆成三个不同帧的分量。不同原子可以来自不同帧，故最佳构型可能从未作为一整帧在 MD 中出现过。晶格改变时允许位置随晶格共同变形。

| 目的 | 对上面命令的调整 |
| --- | --- |
| 同时放开三个角 | 加 `--refine-angles --angle-limit 2` |
| 只调整离子 | 加 `--fixed-cell`，与 `--refine-angles` 互斥 |
| 只调整晶格 | 将 `--moves 50000` 替换成 `--moves 0` |
| 开启势能与力检查 | 配好 ASE 与 Calorine 后，加 `--nep nep.txt` |
| 采用实验标准差 | 确认第三列为正的标准差，再加 `--use-sigma` |
| 检查随机搜索的重复性 | 分别指定不同的 `--seed` 与 `--out`，保持输入、散射参数和阈值不变 |

## 4. 参数速查

### 共用参数与正算

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `--task` | `fit` | 计算入口有 `simulate`、`fit`。启动器无参数时单独运行示例 |
| `--model`、`--dump`、`--unit`、`--gr` | `model.xyz`、`dump.xyz`、`POSCAR`、`G.dat` | 可以使用绝对路径，带空格的路径加引号 |
| `--out` | `simulation` 或 `fit` | 空目录或不存在的路径 |
| `--repeats NA NB NC` | 从晶格推算 | 显式指定正整数对角扩胞倍数 |
| `--engine` | 模拟 `python`，拟合 `rmcprofile` | 可选 `python`、`numba`、`rmcprofile` |
| `--rmcprofile` | 自动查找 | 原生 6.7.9 可执行文件的完整路径 |
| `--b ELEMENT=FM` | 内置表 | 相干散射长度，单位 fm。可用 `--b Cu=7.718 --b S=2.847` 覆盖，元素不可重复 |
| `--dr` | 0.005 Å | 正算原子对直方图间隔，独立于实验步长 |
| `--support` | 随谱尾和超胞尺寸计算 | 正算半径须覆盖全部观测，最外球壳不能触及自镜像 |
| `--qmin`、`--qmax` | 0.45、31.5 Å⁻¹ | 满足 $0\le Q_{\min}< Q_{\max}<\pi/\Delta r$ |
| `--window` | `lorch` | `lorch` 或矩形窗 `box` |
| `--qdamp` | 0 Å⁻¹ | 施加 $\exp[-(Q_{\rm damp}r)^2/2]$，取非负值 |
| `--rmax` | 模拟自动选择 | 仅模拟。输出末端向下取整至网格，须小于最小超胞面间距 |
| `--stride` | 1 | 仅模拟。`10` 表示使用第 1、11、21…帧 |

模拟默认半径取 50 Å、最小超胞面间距的一半减去 `dr`、以及用户显式给出的 `support` 中的最小值。若要作整段对照，请先核对两次运行的 `full_range_A` 与 `periodic_support_A`，在超胞允许时指定相同的 `--support`，模拟用 `--rmax` 覆盖实验末端。超过半个面间距时会计入周期镜像，复制晶胞不会增加独立结构信息。

### 精修与停止条件

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `--strategy` | `auto` | 自动提案、回退、重启和物理筛查。`classic` 用于对照旧版单离子退火，缺少新增筛查 |
| `--targets` | `2 4 5` | 按 1–4 Å、1–10 Å、全谱给出百分数，不要写成小数比例 |
| `--use-sigma` | 关闭 | 默认等权。开启后使用第三列的逆方差 |
| `--moves` | 50000 | 最多尝试的离子提案数，一次可改变多行 |
| `--patience` | 40 | 自动模式连续未改善的提案数，随后尝试剩余晶格搜索和至多两次重启 |
| `--seed` | 42 | 非负整数随机种子 |
| `--save-every` | 约 20 个间隔 | 每隔多少次提案保留快照，另含关键构型。不会抽稀 MD 折叠轨迹 |
| `--strain-limit` | 0.03 | 相对于初始单胞各轴长，独立限制在 ±3% |
| `--lattice-rounds` | 6 | 穿插的晶格搜索轮数，达标时可提前结束 |
| `--fixed-cell` | 关闭 | 保持初始晶格 |
| `--refine-angles`、`--angle-limit` | 固定夹角，放开后默认 ±2° | 各角相对初值的独立变化范围 |
| `--nep` | 关闭 | 自动拟合中指定势文件，检查每原子势能和力的均方根 |

## 5. 逐项核验结果

先看本次退出码。0 表示模拟完成或拟合三段同时达标，3 表示完成搜索但有指标未通过，2 表示计算入口、输入或复核发生错误。发生错误时不要把残留的局部文件当成完整结果。以下命令从本次成功写出的摘要读取原始数值。

```powershell
$s = Get-Content -Raw -Encoding UTF8 .\fit\summary.json | ConvertFrom-Json
$s | Select-Object engine, strategy, frames, attempts, accepted, stop_reason, converged
foreach ($key in '1-4','1-10','full') {
    [pscustomobject]@{
        Range = $key
        Points = $s.points.$key
        InitialPct = $s.initial_rw_percent.$key
        BestPct = $s.rw_percent.$key
        LimitPct = $s.targets_percent.$key
        Passed = $s.passed.$key
    }
}
$s.refined_cell_parameters
$s | Select-Object hard_constraints_verified, histogram_verified, source_max_error_fractional, fold_error_fractional, trajectory_diagnostics_passed, potential_screened
```

### 数值与物理条件分别判断

1. **三段误差**。同一个最佳构型需满足 **1–4 Å ≤ 2%、1–10 Å ≤ 4%、全谱 ≤ 5%**。使用未舍入的 $R_w$，相等通过。`passed` 各项独立，`converged` 要求全部为真。全谱区间见 `full_range_A`，权重见 `weighting`。[计算式与归一化](README.md)给出分子和分母。
2. **来源和正算复核**。检查 `hard_constraints_verified`、`histogram_verified` 和 `source_max_error_fractional`。程序从 `best.xyz` 回读每个原子的 ID、来源帧和晶格，在周期边界下按原始帧重建分数坐标，误差超过 $10^{-9}$ 时终止。最终直方图按最佳坐标重新统计后与搜索结果逐格比较。
3. **轨迹几何**。检查 `trajectory_diagnostics_passed`、`physical_bounds`、`nearest_neighbor_check`、`final_contacts_A` 和 `relative_length_change`。自动模式按 MD 参考晶格判断位移、短接触和可识别的壳层。若位点映射不唯一或某元素对首谷无法识别，对应检查项目会受限。不能把缺失的检查解读为已通过。
4. **势能与力**。`potential_screened=false` 表示未启用势能筛查。启用后查看 `potential_check`。程序在相同候选晶格下重算最多 32 个等间隔完整 MD 帧以及起始帧的能量和力上限。即使通过，也仅说明候选满足所给势和样本的检查条件。谱残差与这些筛查均无法单独证明结构唯一或动力学稳定。
5. **决策过程**。`stop_reason` 为 `converged`、`budget_exhausted` 或 `stalled`。对照 `decisions.jsonl` 的提案、拒绝原因和重启记录，用 `best_step` 与 `best_lattice_round` 在 `lattice.csv` 定位最佳状态。程序执行搜索和判定，使用者负责核实输入、实验条件、允许自由度和势的适用范围。

### 选对结果文件

| 用途 | 文件和列 |
| --- | --- |
| 比较实验、MD 模拟与 MD-RMC 精修 | `simulation/simulation.csv` 的 `r_A,G_mean`，`fit/fit.csv` 的 `r_A,Gobs,Gcalc`。各自按自己的半径作图，不逐行硬拼 |
| 查看差谱 | `fit/fit.csv` 的 `Gobs_minus_Gcalc`，正值表示计算低于观测 |
| 计算距离、配位或检查原子来源 | `best.xyz` 或 `best.rmc6f`。`best.xyz` 的 `md_frame` 从 1 开始 |
| 追踪原始 MD 时间和折叠位置 | `md_unitcell.xyz`，全部输入帧折回原始单胞 |
| 查看搜索过程 | `rmc_supercell.xyz`、`rmc_unitcell.xyz` 和 `lattice.csv`。优化步数没有 MD 时间含义 |
| 查看单胞点云 | `unitcell_accumulated_atoms.cif` 为最佳构型，`rmc_accumulated.cif` 汇集保存的搜索快照 |

设扩胞矩阵为 $S$，单胞数 $m=\det S$。程序按 $f_{\rm unit}=(f_{\rm super}S)\bmod 1$ 折叠。最佳构型的点权重为 $1/m$，累计 $K$ 个快照时为 $1/(mK)$。累计点云包含搜索早期状态，不能当作同一瞬间共同占据的原子做距离计算或当作真实动力学轨迹。

## 6. 全谱误差异常时的排查顺序

- 先比对 `input_sha256`、`elements`、`b_fm`、`atom_mapping`、`supercell_matrix` 与 `number_density_A3`。检查目标文件是否对应相同温度、组成和散射归一化。
- 若整条曲线振幅不符，核对 $G(r)$ 定义、长度单位、散射权重和实验归约。若偏差随 $r$ 增大，结合 `lattice.csv` 核对晶格偏差和是否触及应变上限。高频振荡差异需核对 $Q$ 范围、窗函数及正算半径。
- 保持散射条件相同，分别比较模拟平均、起始单帧、只改晶格、只改离子和联合精修。查阅 `rejections` 和 `decisions.jsonl`，判断候选因何被拒绝。预算耗尽时可用新输出目录增加 `--moves` 或改变种子复核。`stalled` 表示现有搜索策略停滞，无法据此断言不存在满足条件的解。
- 归档输入哈希、运行命令、软件版本、线程数、种子、输出摘要和决策记录。未通过的区间如实保留，不放宽阈值或轨迹约束来改变状态。
