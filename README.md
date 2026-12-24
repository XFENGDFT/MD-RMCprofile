# MD-RMCprofile

本项目由 [XFENG（@XFENGDFT）](https://github.com/XFENGDFT) 主导拟合方案设计、程序开发与测试。

从周期性 MD 超胞轨迹模拟中子对分布函数，或以实验约化对分布函数 $G(r)$ 为目标，交替精修晶格和离子位置。拟合时每个原子只能使用自身某一帧的完整三维分数坐标。程序记录来源帧、晶格变化、三段误差、几何检查和单胞折叠轨迹。

## 下载和一键安装

[下载源码 ZIP](https://github.com/XFENGDFT/MD-RMCprofile/archive/refs/heads/main.zip) · [安装部署与离线打包](INSTALL.md) · [模拟、精修与结果判读](GUIDE.md)

| 使用场景 | 安装 | 验证与示例 |
| --- | --- | --- |
| Windows x64 联网 | 完整解压源码，双击 [install.bat](install.bat)。安装器优先使用已有 Conda，缺少时自动引导创建环境 | 看到 `Installation verified` 后双击 [run.bat](run.bat) |
| Windows x64 离线 | 在联网电脑用 `python make_offline.py` 生成完整 ZIP，复制到目标机，解压后双击 `install.bat` | 无需预装 Python 或 Conda。双击 `run.bat` |
| Linux 或集群 | 使用 Python 3.10+ 启动安装器，在项目目录执行 `sh install.sh` | 执行 `sh run.sh` |

安装目录中的 **`.conda-env` 是独立的 Conda 环境**。Python、NumPy、SciPy 和 pip 由 Conda 管理。Windows x64 采用[固定的包清单](windows-x64.txt)，Linux 采用 [environment.yml](environment.yml)。安装器优先使用现有 Conda，找不到时使用校验过的临时 micromamba。无需手动激活，不向 `base` 安装依赖，也不会覆盖旧版 `.venv`。

安装后自动检查解释器、依赖版本、两帧 MD 模拟和晶格与离子联合精修。无参数启动生成独立的 `mdrmc_demo_*` **合成示例**。处理自己的数据请显式选择任务。Numba、原生 RMCProfile 和 NEP 按需配置。

已有 Conda 的用户可以在安装目录执行 `conda list --prefix ./.conda-env` 查看环境，或先执行 `conda activate ./.conda-env` 再调用 Python。使用 `run.bat` 或 `run.sh` 时会自动选择本项目环境。

### 用自己的数据运行

在数据目录打开 PowerShell，将下方路径改为实际安装位置。基础安装可直接使用 `--engine python`。

```powershell
$run = 'D:\Tools\MD-RMCprofile\run.bat'
& $run --task simulate --engine python --dump dump.xyz --out simulation
& $run --task fit --engine python --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --out fit
```

Linux 在数据目录执行以下命令。每次运行请指定新的或空的输出目录。

```sh
run="$HOME/MD-RMCprofile/run.sh"
sh "$run" --task simulate --engine python --dump dump.xyz --out simulation
sh "$run" --task fit --engine python --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --out fit
```

下文中的 `python md_rmc.py` 可直接替换为 PowerShell 的 `& $run` 或 Linux 的 `sh "$run"`。若直接调用 Python，请使用安装目录下的 `.conda-env` 解释器和脚本完整路径。

模拟默认使用 `--engine python`，拟合默认使用独立安装的 [RMCProfile 6.7.9](https://rmcprofile.ornl.gov/)。Windows 可传入 `--rmcprofile "D:\RMCProfile_package\exe\rmcprofile.exe"`，也可设置 `RMCPROFILE_DIR` 为含 `exe` 的安装根目录，或把可执行文件加入 `PATH`。两种任务都可以显式指定下列计算后端。

| 参数 | 原子对计数方法 |
| --- | --- |
| `--engine python` | NumPy 枚举原子对，适合小体系和对照测试 |
| `--engine numba` | 源码安装时执行 `.\install.bat --numba` 或 `sh install.sh --numba`。使用多线程编译循环，可用 `NUMBA_NUM_THREADS` 指定线程数 |
| `--engine rmcprofile` | 调用 RMCProfile 静态计算分波，再还原各元素对的整数计数 |

### 模拟超胞轨迹

`--task simulate` 可以只提供含晶格的 `dump.xyz`，至少一帧。当前目录若有 `model.xyz` 或 `POSCAR`，程序也会核验它们。模拟无需实验谱。默认逐帧计算，不对原子坐标做时间平均。`--stride 10` 会取第 1、11、21…帧。`--rmax` 控制输出半径，向下取整至网格点。默认取 50 Å、最小超胞面间距的一半减去一个步长和显式指定的 `--support` 中的最小值。

| 文件 | 内容 |
| --- | --- |
| `G_sim.dat` | 两列 $r$ 和各帧等权平均的中子 $G(r)$，已施加指定的 $Q$ 窗和阻尼 |
| `simulation.csv` | 另含 $G(r)$ 的帧间总体标准差、未经加窗的中子加权 $g(r)$ 和按原子数加权的 $g(r)$ |
| `partials.csv` | 未经加窗的各元素对 $g_{ab}(r)$ |
| `summary.json` | 读取和使用的帧数、计算参数、输入哈希及两种平均方法的一致性检查 |

帧间标准差使用总体分母 $F$。相邻 MD 帧可能相关，此值不能直接作为均值的标准误。程序同时对平均原子对计数做一次正算，核对其与逐帧 $G(r)$ 均值的一致性。模拟不产生实验残差或收敛判定。

### 拟合晶格与离子位置

省略 `--task` 时执行 `fit`。默认 `--strategy auto`，程序读取全轨迹建立约束，自主选择提案、晶格步进、回退与停止。默认独立精修单胞 $a,b,c$，固定三个夹角。以下选项均可与 `--task fit` 搭配。

| 参数 | 行为 |
| --- | --- |
| `--strategy auto` | 默认。独立记录每次决定并在接受前执行物理检查 |
| `--strategy classic` | 复现原版单离子退火策略，不使用新增的物理筛查 |
| `--patience 40` | 自动模式连续 40 次未刷新最优记录后尝试余下晶格搜索，最多重启两次 |
| `--nep nep.txt` | 可选。启用与候选晶格匹配的 NEP 势能和力筛查，需 ASE 与 Calorine 的 CPUNEP |
| `--strain-limit 0.03` | 每条轴长相对初始 MD 单胞的变化限制在 ±3% 内 |
| `--refine-angles --angle-limit 2` | 开放 $\alpha,\beta,\gamma$，各自在初值附近 ±2° 内独立变化 |
| `--lattice-rounds 6` | 在离子移动过程中穿插 6 轮晶格搜索 |
| `--fixed-cell` | 固定完整晶格，只精修离子位置 |
| `--moves 0` | 保留初始离子分数坐标，只精修晶格 |
| `--fixed-cell --moves 0` | 仅计算最接近模型的完整 MD 帧 |

### 拟合输入

| 参数 | 默认文件 | 内容 |
| --- | --- | --- |
| `--model` | `model.xyz` | 初始超胞，恰好一帧，给出原子身份、顺序和晶格 |
| `--dump` | `dump.xyz` | 同一超胞至少两帧，按原时间顺序排列，建议预先选取等间隔的平衡轨迹 |
| `--unit` | `POSCAR` | 未扩胞的 VASP 5/6 单胞，须有元素名和显式位置，可用 `--unit unit.vasp` 指定其他文件名 |
| `--gr` | `G.dat` | 实测 $r$、$G(r)$、可选标准差 $\sigma$，空格分隔，单位为 Å、Å⁻²、Å⁻² |

- 支持 GPUMD 扩展 XYZ，按 `Properties` 定位 `species:S:1` 和 `pos:R:3`，允许速度等附加列。晶格向量按行排列，XYZ 为笛卡尔坐标。普通四列 XYZ 的超胞尺寸须用 `--repeats 4 4 4` 明确给出。无晶格的轨迹继承超胞晶格。
- 两个 XYZ 同时有 `id:I:1` 时按 ID 对齐。都没有 ID 时按行对齐，检查元素序列。**同种元素换行无法自动识别**，应在导出前固定排序。拒绝晶格变化、非三维周期条件、原子数或元素不匹配，不自动缩放 NPT 轨迹。
- 谱文件支持 `#` 注释，或 RMCProfile 的首行点数、次行标题格式。半径非负且递增，需要覆盖 1–4 和 1–10 Å。全谱使用文件的全部数据行，包含 1 Å 以下的行。不要传入补零、插值后的辅助谱代替原始观测。这里使用归一化约化 $G(r)=4\pi\rho_0r[g(r)-1]$，不能直接输入无量纲 $g(r)$、未归一化的 Keen 函数或 X 射线 PDF。
- 核对实验的 $Q$ 区间、窗函数和散射长度。默认参数沿用本工具的开发样例，其他仪器和样品应明确指定参数。

```bash
python md_rmc.py --task fit --engine python --unit unit.vasp --gr measured.dat --qmin 0.45 --qmax 31.5 --window lorch --dr 0.005 --qdamp 0 --targets 2 4 5 --moves 50000 --seed 42 --refine-angles --out fit_angles
```

`--window box` 表示矩形窗。`--b Cu=7.718 --b S=2.847` 可覆盖天然元素相干散射长度，单位为 fm。内置常见元素数值参考 [NIST NCNR 散射长度表](https://www.ncnr.nist.gov/resources/n-lengths/list.html)。未收录的元素须手动提供数值。只支持实数散射长度，未建模吸收、磁散射或多相比例。

## 如何判断拟合完成

| 区间 | 默认要求 |
| --- | --- |
| $1 \le r \le 4$ Å | $R_w \le 2\%$ |
| $1 \le r \le 10$ Å | $R_w \le 4\%$ |
| 全部原始观测点 | $R_w \le 5\%$ |

每个区间 $I$ 独立计算

$$
R_w(I)=100\sqrt{\frac{\sum_{i\in I} w_i [G_\mathrm{obs}(r_i)-G_\mathrm{calc}(r_i)]^2}
{\sum_{i\in I} w_i G_\mathrm{obs}(r_i)^2}}.
$$

默认 $w_i=1$，有正标准差时可用 `--use-sigma` 设为 $1/\sigma_i^2$。三段共用一条计算曲线，不分别拟合比例、背景或偏置。程序逐段用未舍入的 $R_w$ 比较，恰好等于阈值也通过。三段在同一个构型上全部通过才记为 `converged=true`。

默认最多尝试 50,000 次提案，可用 `--moves` 调整。自动模式的一次提案可移动一组原子。退出码 0 表示模拟成功或拟合三段达标，3 表示拟合预算耗尽或搜索停滞，2 表示输入、运行或复核出错。未达标仍导出最佳候选，程序不会自动放宽约束。达到阈值无法证明结构唯一或能量稳定。

## 自动拟合

普通拟合使用 NumPy 和 SciPy。大体系可使用 `--engine numba` 加速整套原子对重新计数。对有相应训练势的体系，可选择额外的静态检查。

```bash
python md_rmc.py --task fit --engine python --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --strategy auto --nep nep.txt --out fit_checked
```

- 每段令 $u_j=R_w(I_j)/R_{w,j}^{\rm limit}$。最佳构型及晶格试探先比较 $\sum_j\max(0,u_j-1)^2$，平局再比较 $\max_j u_j$ 和 $\sum_j u_j^2/3$。达标的区间不能抵消其他区间的超差。三段阈值和实验点权重在运行中固定。
- 搜索引导权重与 $\max(1,u_j)$ 成正比。组移动用反传到原子对格点的残差与局部邻居估计方向，在随机抽取的至多 64 个真实帧中为每行选一个完整位置。方向估计最多考虑 6 Å 和最小面间距的一半。每五次穿插一次随机单离子提案。程序按接受情况改变组大小和步长。方向估计不代替完整 PDF 评分。单原子使用精确增量，多原子整表重算。
- 每个候选先检查轨迹来源、全体和分元素位移均方根。位点映射唯一时，逐单胞位点检查所有副本的位移均方根。超出 MD 整帧极值范围时优先撤回造成越界的行，重新检查整套构型。所有几何检查使用未变形的 MD 参考晶格。
- 在 4 Å 和半面间距内，逐元素对统计累计原子对数。到平均累计数首次超过原子总数 0.25% 的格点为止，任何格点都不能超过 MD 各帧的最大累计数。未达到此计数时检查所有可用格点。另检查有向最近邻距离下包络。若分波能解析出首峰与峰后首谷，就用谷所在格的外边缘作第一壳层上限，壳层内总对数必须落入 MD 帧范围。定位峰谷采用 0.05 Å 高斯宽度和 0.25、0.15 的峰、谷显著度。实验谱和实际计数保持原值。某一对没有可解析的谷时，结果中不会列出该配位检查。
- 对通过约束的提案，刷新最佳记录或当前引导代价下降时接受。其他提案可按日志中的退火概率接受。每次重启从已核验的最佳构型出发，改变移动规模。此过程用于离散优化，不能把接受频率解释成热平衡概率。
- `--nep` 仅用于自动拟合。程序抽取最多 32 个等间隔的完整 MD 帧，额外包含起始帧。每次遇到新的候选晶格时，保持对照帧的分数坐标不变，在同一晶格下重算势能和力并缓存上限。对本来会被接受的晶格和离子试探，只要每原子势能或 $\sqrt{\sum_i|F_i|^2/N}$ 高于对照最大值就拒绝。此选项增加计算量，需提供适用于相应元素和状态的势文件。未启用时 `potential_screened=false`。筛查仅检验与给定势和样本的一致性，不能证明动力学稳定。
- `decisions.jsonl` 保存起始帧、试探晶格、每次移动的原子行号和来源帧号（均从 1 开始）、引导权重、退火随机数、拒绝原因、重启与停止事件。几何不合格的候选会在 PDF 计算前被拒绝。重启时恢复历史最佳索引。用于记录的位点标号依照 POSCAR。
- `summary.json` 中的 `stop_reason` 分为 `converged`、`stalled`、`budget_exhausted`。`physical_bounds` 记录位移范围、短程越界和已识别壳层的计数。`potential_check` 仅在启用 NEP 时出现。重启不会放宽任何阈值。

## 物理与数值约定

### 轨迹硬约束

设 $A_0$ 为原始 MD 超胞晶格，$A$ 为当前超胞晶格。第 $i$ 个原子使用来源帧 $t_i$ 的完整三维分数坐标

$$
f_i=(x_i^{(t_i)} A_0^{-1})\bmod 1,\qquad x_i'=f_i A .
$$

不插值、不跨原子借用坐标，也不拼接不同帧的分量。初始状态选取相对 `model.xyz` 周期均方根位移最小的完整 MD 帧。若原子从同一帧整体随晶格变形，它们的笛卡尔坐标也会随之改变。

经典模式（`--strategy classic`）每次均匀选择一个原子，再均匀选择其他帧号之一。帧号空间上的提案对称，重复出现的位置自然具有更大抽样权重。原始 MD 晶格下的各元素对最短距离由全帧计算，搜索上限为最小面间距的一半。移动在原始晶格下必须满足这些下限 $d_{ab}$。精修后再按实际晶格复核下界 $\sigma_{\min}(A_0^{-1}A)d_{ab}$，其中 $\sigma_{\min}$ 是最小奇异值。

经典退火令 $u_j=R_w(I_j)/R_{w,j}^{\rm limit}$，优化函数 $E=\sum_j u_j^2/3$。对第 $k$ 次离子提案使用 $T_k=\max(E_0,1)10^{-2k/M}/N$，$M$ 是提案预算，$N$ 是超胞原子数。满足硬约束后按 $\min(1,\exp[-\Delta E/(2T_k)])$ 接受。达到全部阈值的构型直接保留并终止。在离子接受状态和每轮晶格搜索结果中优先保存 $\max_j u_j$ 最小者，平局用 $E$ 排序。退火参数没有物理温度含义。

### 晶格搜索和构型复核

扩胞矩阵 $S$ 在精修中保持不变。程序从 $S^{-1}A_0$ 出发，在单胞基底内搜索。固定夹角时分别缩放三个基矢。开放夹角时由边长和夹角重建正定的度量矩阵，用 Cholesky 分解保持晶格取向约定。每次变更晶格都会重新计算体积、数密度、周期镜像和全部原子对直方图。自动模式按上述联合评分筛选，经典模式按 $E$ 下降或三段全部达标接受晶格变更。无效度量、径向范围触及自身周期镜像或最小距离下界落入零号格的试探会被跳过。

程序重新读入 `best.xyz`，逐个核对原子 ID、元素、来源帧和周期等价的分数坐标。`summary.json` 中的 `hard_constraints_verified` 表示通过这些检查以及距离、晶格边界和折叠检查。检查失败时会报错。

不同帧混合可能改变关联。程序还在原始 MD 晶格下执行两项统计检查。

- 比较拟合构型相对模型的均方根位移与各 MD 帧的取值范围，记录 `within_md_rms_range`。
- 对每一种中心元素和邻居元素，逐帧排序每个中心原子的最近邻距离。短程检查上界取各帧最短距离的最大值。在此范围内，若拟合距离排序第 $k$ 项低于全部 MD 帧的第 $k$ 项最小值，则记录超出样本范围的秩数 `ranks_outside_md`。

两项统计检查都通过时 `trajectory_diagnostics_passed=true`。经典模式只报告两项警告，自动模式把它们作为硬约束。通过几何检查仍不能证明能量、动力学稳定性或完整多体分布符合要求。

### 中子 PDF 正算

使用 RMCProfile 后端时，程序静态计算各模拟帧或拟合初始状态、试探晶格和最佳状态的各元素对 $g_{ab}$。Python 负责带约束的蒙特卡洛移动、距离直方图增量、窗函数及评分。每次原生计算都在独立临时目录进行，原子位移设为零，检查退出状态、结束标记、接受移动数、分量顺序、网格和计数的整数性。原生计算的辅助等距谱只供生成分波使用。模拟时用 $-4\pi\rho_0r$ 生成辅助谱。拟合残差始终在原测量点计算。

记 $H_{ab,k}$ 为每个原始超胞的不重复原子对计数，$r_k=k\Delta r$，$k$ 从 1 开始。使用完整球壳体积和相干散射权重

$$
V_k=4\pi\Delta r\left(r_k^2+\frac{\Delta r^2}{12}\right),\qquad
H_{ab,k}=\frac{N_aN_b V_k}{V(1+\delta_{ab})}g_{ab}(r_k),
$$

$$
G_k=\frac{4\pi r_k}{V_k}\sum_{a\le b}
\frac{2b_a b_b H_{ab,k}}{N\bar b^2}-4\pi \rho_0r_k,
\qquad \bar b=\sum_a N_a b_a/N,\quad \rho_0=N/V .
$$

单原子位移只更新涉及该原子的对，成组改变离子位置时重新统计全部原子对。最终重新从坐标计算，逐元素对、逐格比较整数直方图，并复核三段 $R_w$、距离下限和周期折叠。静态工作流参考 [RMCProfile 6.7.9 手册](https://rmcprofile.ornl.gov/wp-content/uploads/2023/11/rmcprofilemanual.pdf) 和 [rmcprofile-skill 的 Python 工具](https://github.com/fabiocampolim-design/rmcprofile-skill/blob/main/scripts/rmcprofile_tools.py)。

对约化 PDF 作奇延拓，用 FFT 完成线性卷积。核函数为

$$
K(x)=\frac1\pi\int_{Q_{\min}}^{Q_{\max}} W(Q)\cos(Qx)\,dQ .
$$

Lorch 窗采用 $W(Q)=\sin(\pi Q/Q_{\max})/(\pi Q/Q_{\max})$，矩形窗取 1。仅将计算曲线插值到实验网格，随后乘 $\exp[-(Q_\mathrm{damp}r)^2/2]$。要求 $Q_{\max}<\pi/\Delta r$。

`--support` 控制正算距离上限，必须覆盖全谱。默认尽量在谱尾多保留 2–5 Å。若超过半个超胞面间距，程序显式计入所需周期镜像，原生计算按需平铺再归一回原超胞。最外球壳必须小于原超胞最小面间距，以排除自镜像项。平铺不增加独立结构信息。长距离结果可能受周期重复及截断影响，建议增加超胞尺寸并改变 `--support` 复核。

### 单胞折叠与文件

以行为晶格向量，验证 $A_\mathrm{super}=S A_\mathrm{unit}$ 和每个元素的计量。$S$ 为整数矩阵，单胞数 $m=\det S$。折叠使用 $f_\mathrm{unit}=(f_\mathrm{super}S)\bmod 1$。非对角扩胞也使用完整矩阵。最佳构型的 RMC6F 在可唯一匹配对角扩胞时保留 POSCAR 位点，否则用显式 P1 表示，实际变换仍保存在 JSON 中。

| 文件 | 解释 |
| --- | --- |
| `summary.json` | 三段 Rw、逐段 `passed`、整体 `converged`、晶格、帧号、几何检查、散射长度和输入 SHA-256 |
| `decisions.jsonl` | 自动拟合的逐步决策。记录接受和拒绝的提案，按 `best_step` 和 `best_lattice_round` 定位选中构型 |
| `lattice.csv` | 逐快照的离子提案次数、晶格轮次、六个单胞参数和三段 Rw |
| `fit.csv` | 原始 $r$、观测、计算、观测减计算、可选原始 $\sigma$ |
| `best.xyz`、`best.rmc6f` | 最佳超胞。XYZ 保留模型顺序、原子 ID 与从 1 开始的 `md_frame` |
| `md_unitcell.xyz` | 全部输入 MD 帧折回原始单胞，保留原始 `Time` 标记 |
| `rmc_supercell.xyz`、`rmc_unitcell.xyz` | 按各步晶格同步保存超胞和折叠快照，含起点、最佳和终点 |
| `unitcell_accumulated_atoms.cif` | 最佳构型的单胞点云，权重 $1/m$ |
| `rmc_accumulated.cif` | 各快照的分数坐标投到最佳单胞，汇总 $K$ 个构型，每点权重 $1/(mK)$ |
| `initial.log`、`best.log`、`lattice.log`、`simulation.log` | 原生后端相应阶段最后一次静态计算日志 |

`--out` 须为空目录或尚未存在的目录。`--save-every` 按提案次数保存 RMC 轨迹，默认约 20 个间隔。原始 MD 全帧折叠不受此参数影响。坐标缓存使用约 $24FN$ 字节临时磁盘空间。长轨迹应预留输出空间，避免过密保存。

RMC 快照包含优化早期状态，累积文件仅供查看搜索轨迹。统计点云不能作为同时占据的结构计算接触、配位或扩散系数。分析最佳拟合时使用 `best.xyz` 或 `best.rmc6f`，并先检查 `summary.json` 的 `converged`。

## 验证

在项目目录使用安装后的环境。Windows PowerShell 执行

```powershell
.\install.bat --check
.\.conda-env\python.exe -m unittest -v
```

Linux 执行

```sh
sh install.sh --check
.conda-env/bin/python -m unittest -v
```

安装测试还会检查损坏的包是否被拒绝、已有环境能否保留、可选依赖安装是否保护 Conda 版本，以及 `--check` 会不会意外创建环境。科学计算测试使用临时生成的合成数据，覆盖独立正弦积分、球壳归一化、显式周期镜像枚举、三斜晶格、跨边界移动、原子 ID、错误输入、阈值相等和刚超限、未收敛路径、多随机种子混合帧反演及折叠占位。另有逐帧均值和标准差、分波、独立轴长、单角和双角变化、短接触计数及晶格与离子联合精修测试。缺少 RMCProfile 或可选的 Numba 时，相关测试会明确显示跳过。

自动模式还覆盖分组提案、逐行回退、来源重建、停滞重启、位点位移和壳层范围。势能接口测试使用可控的替代计算器，检查能量或力超限能否否决已满足三段 Rw 的提案。实际使用 NEP 时仍需单独核验势文件和对照构型。
