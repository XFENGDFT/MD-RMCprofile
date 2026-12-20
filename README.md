# MD-RMCprofile

用固定晶格的 MD 轨迹约束中子约化对分布函数 $G(r)$ 的反向蒙特卡洛拟合。程序保存可追溯的最佳超胞、各步原子的 MD 来源帧、单胞折叠轨迹和累积点云。

## 快速开始

使用 Python 3.10 及以上版本。默认需要独立安装 [RMCProfile 6.7.9](https://rmcprofile.ornl.gov/)，仓库不含二进制程序、实验数据或研究构型。

```bash
python -m pip install -r requirements.txt
python md_rmc.py --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat --out fit
```

Windows 可以传入 `--rmcprofile "D:\RMCProfile_package\exe\rmcprofile.exe"`。也可以设置 `RMCPROFILE_DIR` 为包含 `exe` 的安装根目录，或把可执行文件加入 `PATH`。仅使用 Python 时加 `--engine python`，全量原子对枚举的计算量为 $O(N^2)$，适用于小体系和对照测试。

### 四个输入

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
python md_rmc.py --unit unit.vasp --gr measured.dat --qmin 0.45 --qmax 31.5 --window lorch --dr 0.005 --qdamp 0 --targets 3 4 5 --moves 50000 --seed 42 --out fit
```

`--window box` 表示矩形窗。`--b Cu=7.718 --b S=2.847` 可覆盖天然元素相干散射长度，单位为 fm。内置常见元素数值参考 [NIST NCNR 散射长度表](https://www.ncnr.nist.gov/resources/n-lengths/list.html)。未收录的元素须手动提供数值。只支持实数散射长度，未建模吸收、磁散射或多相比例。

## 如何判断拟合完成

| 区间 | 默认要求 |
| --- | --- |
| $1 \le r \le 4$ Å | $R_w<3\%$ |
| $1 \le r \le 10$ Å | $R_w<4\%$ |
| 全部原始观测点 | $R_w<5\%$ |

每个区间 $I$ 独立计算

$$
R_w(I)=100\sqrt{\frac{\sum_{i\in I} w_i [G_\mathrm{obs}(r_i)-G_\mathrm{calc}(r_i)]^2}
{\sum_{i\in I} w_i G_\mathrm{obs}(r_i)^2}}.
$$

默认 $w_i=1$，有正标准差时可用 `--use-sigma` 设为 $1/\sigma_i^2$。三段共用一条计算曲线，不分别拟合比例、背景或偏置。三个严格不等式须在同一个构型上同时成立，重叠区间只用于优化和验收。

默认最多提案 50,000 次，可用 `--moves` 调整。`--moves 0` 只评估初始构型。退出码 0 表示三段达标，3 表示用完提案仍未达标，2 表示输入、运行或复核出错。未达标仍导出最佳候选，程序不会自动放宽约束。比较随机种子、径向截断、MD 采样及独立配位统计，有助于判断结果稳健性。达到阈值无法证明结构唯一。

## 物理与数值约定

### 轨迹硬约束

设 $F$ 为轨迹帧数，$i$ 为原子编号。每个原子的位置只能取自它自己的离散样本集合 $\{x_i^{(1)},\ldots,x_i^{(F)}\}$，按周期等价处理。初始状态选取相对 `model.xyz` 最小周期均方根位移的完整 MD 帧。模型若恰在轨迹中即可原样起步，否则保留最近整帧的原子间相关性。所有初始和候选坐标均有 MD 帧号。

每次均匀选择一个原子，再均匀选择其他帧号之一。帧号空间上的提案对称，重复出现的位置自然具有更大抽样权重。按元素对取 MD 全部帧中的最短周期距离作为硬下限，搜索上限为最小面间距的一半。程序拒绝产生更短接触的移动。不同原子可以取自不同帧，因而只保证逐原子的空间支持及上述接触约束，不保证多体关联、能量或配位都与 MD 一致。

令 $u_j=R_w(I_j)/R_{w,j}^{\rm limit}$，优化函数 $E=\sum_j u_j^2/3$。对第 $k$ 次提案使用 $T_k=\max(E_0,1)10^{-3k/M}/N$，$M$ 是提案预算，$N$ 是超胞原子数。满足硬约束后按 $\min(1,\exp[-\Delta E/(2T_k)])$ 接受。达到全部阈值的构型直接保留并终止。优先保存 $\max_j u_j$ 最小的已接受状态，平局用 $E$ 排序。这里的退火参数没有物理温度含义。

### 中子 PDF 正算

默认由 RMCProfile 静态计算初始和最佳状态的各元素对 $g_{ab}$。Python 负责带约束的蒙特卡洛移动、距离直方图增量、窗函数及评分。每次原生计算都在独立临时目录进行，原子位移设为零，检查退出状态、结束标记、接受移动数、分量顺序、网格和计数的整数性。原生计算的辅助等距谱只供生成部分对分布使用。实验残差始终在原测量点计算。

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
| `summary.json` | 是否收敛、三段 Rw、点数、帧号、元素顺序、距离下限、散射长度与输入 SHA-256 |
| `fit.csv` | 原始 $r$、观测、计算、观测减计算、可选原始 $\sigma$ |
| `best.xyz`、`best.rmc6f` | 最佳超胞。XYZ 保留模型顺序、原子 ID 与从 1 开始的 `md_frame` |
| `md_unitcell.xyz` | 全部输入 MD 帧折回单胞，保留原始 `Time` 标记 |
| `rmc_supercell.xyz`、`rmc_unitcell.xyz` | 同步保存搜索过程的超胞和折叠快照，含起点、最佳和终点 |
| `unitcell_accumulated_atoms.cif` | 最佳构型的单胞点云，权重 $1/m$ |
| `rmc_accumulated.cif` | 汇总 $K$ 个 RMC 记录构型，每个点权重 $1/(mK)$ |
| `initial.log`、`best.log` | 原生后端的静态计算日志 |

`--out` 须为空目录或尚未存在的目录。`--save-every` 按提案次数保存 RMC 轨迹，默认约 20 个间隔。原始 MD 全帧折叠不受此参数影响。坐标缓存使用约 $24FN$ 字节临时磁盘空间。长轨迹应预留输出空间，避免过密保存。

RMC 快照包含优化早期状态，累积文件仅供查看搜索轨迹。统计点云不能作为同时占据的结构计算接触、配位或扩散系数。分析最佳拟合时使用 `best.xyz` 或 `best.rmc6f`，并先检查 `summary.json` 的 `converged`。

## 验证

```bash
python -m unittest -v
```

测试使用临时生成的合成数据，覆盖独立正弦积分、球壳归一化、周期镜像暴力枚举、三斜晶格、跨边界移动、原子 ID、错误输入、严格阈值、未收敛路径、多随机种子混合帧反演和折叠占位。找到 RMCProfile 时额外运行原生端到端测试，缺少可执行文件会明确显示跳过。
