# MD-RMCprofile

从周期性 MD 超胞轨迹模拟中子对分布函数，或以实验约化对分布函数 $G(r)$ 为目标，交替精修晶格和离子位置。拟合时每个原子只能使用自身某一帧的完整三维分数坐标。程序记录来源帧、晶格变化、三段误差、几何检查和单胞折叠轨迹。

## 快速开始

使用 Python 3.10 及以上版本。仓库只提供源代码、文档和合成测试。请在数据目录中运行，并将脚本路径替换为实际路径。

```bash
python -m pip install -r requirements.txt
python md_rmc.py --task simulate --dump dump.xyz --out simulation
python md_rmc.py --task fit --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --out fit
```

模拟默认使用 `--engine python`，拟合默认使用独立安装的 [RMCProfile 6.7.9](https://rmcprofile.ornl.gov/)。Windows 可传入 `--rmcprofile "D:\RMCProfile_package\exe\rmcprofile.exe"`，也可设置 `RMCPROFILE_DIR` 为含 `exe` 的安装根目录，或把可执行文件加入 `PATH`。两种任务都可以显式指定下列计算后端。

| 参数 | 原子对计数方法 |
| --- | --- |
| `--engine python` | NumPy 枚举原子对，适合小体系和对照测试 |
| `--engine numba` | 先执行 `python -m pip install numba`。使用多线程编译循环，可用 `NUMBA_NUM_THREADS` 指定线程数 |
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

省略 `--task` 时执行 `fit`。默认独立精修单胞 $a,b,c$，固定三个夹角。以下选项均可与 `--task fit` 搭配。

| 参数 | 行为 |
| --- | --- |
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
python md_rmc.py --task fit --unit unit.vasp --gr measured.dat --qmin 0.45 --qmax 31.5 --window lorch --dr 0.005 --qdamp 0 --targets 2 4 5 --moves 50000 --seed 42 --refine-angles --out fit_angles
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

默认最多尝试 50,000 次离子移动，可用 `--moves` 调整。退出码 0 表示模拟成功或拟合三段达标，3 表示预算用尽仍未达标，2 表示输入、运行或复核出错。未达标仍导出最佳候选，程序不会自动放宽约束。达到阈值无法证明结构唯一或能量稳定。

## 物理与数值约定

### 轨迹硬约束

设 $A_0$ 为原始 MD 超胞晶格，$A$ 为当前超胞晶格。第 $i$ 个原子使用来源帧 $t_i$ 的完整三维分数坐标

$$
f_i=(x_i^{(t_i)} A_0^{-1})\bmod 1,\qquad x_i'=f_i A .
$$

不插值、不跨原子借用坐标，也不拼接不同帧的分量。初始状态选取相对 `model.xyz` 周期均方根位移最小的完整 MD 帧。若原子从同一帧整体随晶格变形，它们的笛卡尔坐标也会随之改变。

每次均匀选择一个原子，再均匀选择其他帧号之一。帧号空间上的提案对称，重复出现的位置自然具有更大抽样权重。原始 MD 晶格下的各元素对最短距离由全帧计算，搜索上限为最小面间距的一半。移动在原始晶格下必须满足这些下限 $d_{ab}$。精修后再按实际晶格复核下界 $\sigma_{\min}(A_0^{-1}A)d_{ab}$，其中 $\sigma_{\min}$ 是最小奇异值。

令 $u_j=R_w(I_j)/R_{w,j}^{\rm limit}$，优化函数 $E=\sum_j u_j^2/3$。对第 $k$ 次离子提案使用 $T_k=\max(E_0,1)10^{-2k/M}/N$，$M$ 是提案预算，$N$ 是超胞原子数。满足硬约束后按 $\min(1,\exp[-\Delta E/(2T_k)])$ 接受。达到全部阈值的构型直接保留并终止。在离子接受状态和每轮晶格搜索结果中优先保存 $\max_j u_j$ 最小者，平局用 $E$ 排序。退火参数没有物理温度含义。

### 晶格搜索和构型复核

扩胞矩阵 $S$ 在精修中保持不变。程序从 $S^{-1}A_0$ 出发，在单胞基底内搜索。固定夹角时分别缩放三个基矢。开放夹角时由边长和夹角重建正定的度量矩阵，用 Cholesky 分解保持晶格取向约定。每次变更晶格都会重新计算体积、数密度、周期镜像和全部原子对直方图。每轮按 $E$ 下降或三段全部达标接受晶格变更。无效度量、径向范围触及自身周期镜像或最小距离下界落入零号格的试探会被跳过。

程序重新读入 `best.xyz`，逐个核对原子 ID、元素、来源帧和周期等价的分数坐标。`summary.json` 中的 `hard_constraints_verified` 表示通过这些检查以及距离、晶格边界和折叠检查。检查失败时会报错。

不同帧混合可能改变关联。程序还在原始 MD 晶格下执行两项统计检查。

- 比较拟合构型相对模型的均方根位移与各 MD 帧的取值范围，记录 `within_md_rms_range`。
- 对每一种中心元素和邻居元素，逐帧排序每个中心原子的最近邻距离。短程检查上界取各帧最短距离的最大值。在此范围内，若拟合距离排序第 $k$ 项低于全部 MD 帧的第 $k$ 项最小值，则记录超出样本范围的秩数 `ranks_outside_md`。

两项统计检查都通过时 `trajectory_diagnostics_passed=true`。这些警告独立于三段 $R_w$，不承担能量、动力学稳定性或完整多体分布的判定。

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

原子位移只更新涉及该原子的对。最终重新从坐标计算，逐元素对、逐格比较整数直方图，并复核三段 $R_w$、距离下限和周期折叠。静态工作流参考 [RMCProfile 6.7.9 手册](https://rmcprofile.ornl.gov/wp-content/uploads/2023/11/rmcprofilemanual.pdf) 和 [rmcprofile-skill 的 Python 工具](https://github.com/fabiocampolim-design/rmcprofile-skill/blob/main/scripts/rmcprofile_tools.py)。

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

```bash
python -m unittest -v
```

测试使用临时生成的合成数据，覆盖独立正弦积分、球壳归一化、显式周期镜像枚举、三斜晶格、跨边界移动、原子 ID、错误输入、阈值相等和刚超限、未收敛路径、多随机种子混合帧反演及折叠占位。另有逐帧均值和标准差、分波、独立轴长、单角和双角变化、短接触计数及晶格与离子联合精修测试。缺少 RMCProfile 或可选的 Numba 时，相关测试会明确显示跳过。
