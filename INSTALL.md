# MD-RMCprofile 安装与部署

[返回首页](README.md) · [数据准备、模拟、精修与判读](GUIDE.md)

目标是先让程序在一套已知答案的合成数据上跑通，再用自己的实验谱。**基础版可以同时做 MD 模拟和晶格–离子联合精修**。训练势、原生 RMCProfile、Numba 都按需配置。

| 目标环境 | 需要准备 | 第一次运行 |
| --- | --- | --- |
| Windows x64，可以联网 | [源码 ZIP](https://github.com/XFENGDFT/MD-RMCprofile/archive/refs/heads/main.zip)，完整解压 | 双击 `install.bat`，成功后双击 `run.bat` |
| Windows x64，不能联网或没有 Python | 从联网机带入下文生成的 `MD-RMCprofile-Windows-x64.zip` | 完整解压，双击 `install.bat`，再双击 `run.bat` |
| Linux 工作站或集群 | 64 位 Python 3.10+，带 `venv` 和 `ensurepip`，适用的 NumPy、SciPy 二进制包 | `sh install.sh` 后执行 `sh run.sh` |
| 已安装，想复核环境 | 保持原安装位置 | Windows 用 `.\install.bat --check`，Linux 用 `sh install.sh --check` |

## 1. Windows 首次安装

1. 在资源管理器中解压整个 ZIP，进入包含 `install.bat`、`install.py`、`md_rmc.py` 的目录。不要从压缩包预览窗口直接运行。建议用普通用户有写权限、路径相对较短且准备长期保留的目录。以下示例假设安装在 `D:\Tools\MD-RMCprofile`。
2. 双击 **install.bat**。程序在安装目录创建 `.venv`，用 pip 安装 [基础依赖](requirements.txt)，检查包依赖关系和导入，然后运行临时的合成模拟与精修。看到 `PASS (python)` 和 `Installation verified` 表示自检通过。无需全局安装依赖或激活环境。
3. 双击 **run.bat** 保存一次完整示例。控制台的 `Synthetic example` 行给出新目录。打开其中的 `simulation\simulation.csv`、`fit\fit.csv` 和 `fit\summary.json`。再次双击会另建示例，原有结果保留。
4. 实验数据放在独立的工作目录，按 [操作手册](GUIDE.md) 传入任务参数。双击启动默认只处理合成数据。

若想保留日志，在安装目录地址栏输入 `powershell`，按回车，执行下列命令。`MD_RMC_NO_PAUSE` 用于脚本调用，设置仅作用于本终端及其子进程。

```powershell
$env:MD_RMC_NO_PAUSE = '1'
.\install.bat *> install.log
$code = $LASTEXITCODE
Get-Content -Encoding UTF8 .\install.log -Tail 20
if ($code -ne 0) { throw "安装失败，退出码 $code" }
.\install.bat --check
.\run.bat --help
```

### Windows 如何选择 Python

- 已有本项目的 `.venv` 时优先复用。新装时可以显式设置 `MD_RMC_PYTHON` 为 64 位 Python 3.10+ 的可执行文件路径。不要把附加参数写到路径变量中。
- 完整离线包默认使用随包的 CPython 3.13.17 x64。请在全新解压位置安装，保持 `MD_RMC_PYTHON` 未设置，避免其他解释器与随附的 `cp313` 二进制包不匹配。
- 普通源码版依次尝试已解压的项目专用 Python、`py -3`、`python`。均不可用时，Windows x64 脚本使用系统的 `curl.exe` 下载 [Python NuGet 包](https://www.nuget.org/packages/python/)，用 `certutil.exe` 比较脚本内固定的 SHA-256，再用 `tar.exe` 解压到 `.python-3.13.17`。此目录是虚拟环境的基础解释器，请保留。详见 [Python 的 Windows 发行方式](https://docs.python.org/3/using/windows.html)。
- 安装脚本不改系统 PATH。联网安装需要能访问所用的 Python 包索引和下载站点。网络受限时使用完整离线包，无需禁用证书检查。

首次指定其他解释器的例子如下。路径请换成本机实际值。

```powershell
$env:MD_RMC_PYTHON = 'D:\Python313\python.exe'
.\install.bat
.\.venv\Scripts\python.exe -m pip check
```

## 2. 制作 Windows x64 完整离线包

**GitHub 的源码 ZIP 不含二进制包**。在有网络、装有 Python 3.10+ 的电脑上，进入完整源码目录。打包器仅用 Python 标准库，可在不同操作系统上制作 Windows x64 包。

```powershell
python .\make_offline.py
Get-FileHash .\MD-RMCprofile-Windows-x64.zip -Algorithm SHA256
```

打包器从 NuGet 读取 CPython，从 PyPI 查询并下载指定的 Windows x64 wheel。它按白名单收集源码、说明和测试，逐个核对三个依赖的 SHA-256，检查 ZIP 完整性并输出成品哈希。已有同名 ZIP 时停止。可用 `--out D:\Transfer\mdrmc-v2.zip` 指定其他文件，父目录须存在。

若已有包缓存，将下列三个原始文件放入同一目录，执行 `python .\make_offline.py --cache D:\Cache\mdrmc`。该模式无需联网。

| 缓存文件 | 校验值位置 |
| --- | --- |
| `python.3.13.17.nupkg` | [install.bat](install.bat) 中的 `DIGEST` |
| `numpy-2.5.5-cp313-cp313-win_amd64.whl` | [windows-x64.txt](windows-x64.txt) |
| `scipy-1.18.1-cp313-cp313-win_amd64.whl` | [windows-x64.txt](windows-x64.txt) |

把 ZIP 和单独记录的哈希传到目标机。使用 `Get-FileHash` 核对传输前后的值，解压后保持 `wheelhouse` 与 `install.bat` 同级。双击安装时会自动使用本地包以及 pip 的 `--no-index --require-hashes`。原始包内附各自的许可文件。此基础包只面向 Windows x64，未包含 Numba、RMCProfile、ASE、Calorine、NEP 势或实验数据。

## 3. Linux 与无外网集群

### 联网安装

下载并解压源码，或使用 Git。若源码已在本地，从进入项目目录开始即可。

```sh
git clone https://github.com/XFENGDFT/MD-RMCprofile.git "$HOME/MD-RMCprofile"
cd "$HOME/MD-RMCprofile"
python3 -V
python3 -c "import venv, ensurepip, platform; print(platform.machine())"
sh install.sh
sh install.sh --check
sh run.sh
```

如果使用软件模块或管理好的 Python 环境，先加载对应版本。可在第一次安装前指定 `export MD_RMC_PYTHON=/path/to/python3`。批处理作业也需要能访问这个基础解释器及其运行库。项目使用 [Python venv](https://docs.python.org/3/library/venv.html)，请在计算节点可见的最终位置创建环境。

### 离线 wheel 目录

在与目标节点的系统、CPU 架构、Python 主次版本及二进制兼容性匹配的联网环境中下载。`x86_64` 和 `aarch64` 的二进制包须分开准备。

```sh
python3 -m pip download --only-binary=:all: -r requirements.txt -d wheelhouse
```

把源码和 `wheelhouse` 一起传到目标机。在该机源码目录执行

```sh
sh install.sh --offline ./wheelhouse
sh install.sh --check
.venv/bin/python -m unittest -v
```

如果还需要 Numba，在下载命令末尾追加 `numba`，安装时加 `--numba`。Windows 已有匹配的 Python 时也支持 `.\install.bat --offline D:\wheels`。此处的 `--offline DIR` 使用用户准备的包目录和通用依赖版本条件，用户负责验证来源。Windows 完整离线包请直接双击安装，以启用随包的版本和哈希锁定。命令参数可查阅 [pip download](https://pip.pypa.io/en/stable/cli/pip_download/) 和 [pip install](https://pip.pypa.io/en/stable/cli/pip_install/)。

### Slurm 示例

下例假定在共享路径安装了 Numba，数据目录中已有四个输入文件。将脚本保存为数据目录内的 `fit.slurm`，核对分区、CPU 数、实验参数和输出名后执行 `sbatch fit.slurm`。示例使用单进程多线程，未指定作业时间上限。

```sh
#!/bin/sh
#SBATCH --job-name=mdrmc
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=mdrmc-%j.log
set -eu
cd "$SLURM_SUBMIT_DIR"
root="$HOME/MD-RMCprofile"
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
sh "$root/run.sh" --task fit --engine numba --strategy auto \
    --model model.xyz --dump dump.xyz --unit POSCAR --gr G.dat \
    --targets 2 4 5 --seed 42 --out "fit-$SLURM_JOB_ID"
```

拟合会在临时磁盘缓存约 `24 × 帧数 × 超胞原子数` 字节的三维双精度坐标。另需给原始轨迹、输出轨迹、日志和运行内存留余量。模拟是逐帧处理。若默认临时分区不足，请在启动前把 Linux 的 `TMPDIR` 或 Windows 的 `TEMP` 和 `TMP` 指向有足够空间、已存在且可写的目录。作业结束后检查日志、退出码和 `summary.json`。退出码 3 表示已输出未达标的候选。

## 4. 可选后端和势能检查

下列命令均在安装目录执行。Windows 完整离线包仅带基础依赖，扩展安装建议使用单独解压的源码版，或指定备有全部兼容包的 `--offline DIR`。

### Numba

```powershell
.\install.bat --numba
.\install.bat --check --numba
$env:NUMBA_NUM_THREADS = '4'
```

```sh
sh install.sh --numba
sh install.sh --check --numba
export NUMBA_NUM_THREADS=4
```

使用时显式传 `--engine numba`。首次运行包含编译时间，线程数不要超过作业实际获配的 CPU 数。基础安装的导入检查不会自动验证此后端。

### 原生 RMCProfile 6.7.9

从 [RMCProfile 官方站点](https://rmcprofile.ornl.gov/) 另行取得适用版本，保留安装包的目录结构和运行库。按下例测试实际可执行文件。路径含空格时保留引号。

```powershell
$env:RMCPROFILE_DIR = 'D:\Tools\RMCProfile_package'
.\.venv\Scripts\python.exe .\demo.py --check --engine rmcprofile --rmcprofile "$env:RMCPROFILE_DIR\exe\rmcprofile.exe"
```

```sh
export RMCPROFILE_DIR="$HOME/RMCProfile_package"
.venv/bin/python demo.py --check --engine rmcprofile --rmcprofile "$RMCPROFILE_DIR/exe/rmcprofile"
```

也可将可执行文件所在目录加入 PATH。`RMCPROFILE_DIR` 指向包含 `exe` 子目录的安装根目录。`--rmcprofile` 指向程序文件本身，不接受 `.bat` 或 `.cmd`。原生程序只负责静态分波计数，MD 样本选择、精修和判定仍由本项目完成。

### NEP 势能与力检查

源码版可用 `.\install.bat --nep` 或 `sh install.sh --nep` 安装 ASE 和 Calorine。没有适配当前平台的预编译包时可能需要 C++ 编译环境，参见 [Calorine 安装说明](https://calorine.materialsmodeling.org/get_started/installation.html)。可以与 `--numba` 合用。

运行 `.\install.bat --check --nep` 或 `sh install.sh --check --nep` 检查模块导入。正式拟合还要自行提供适用的势文件，传入 `--task fit --strategy auto --nep nep.txt`。安装自检没有验证任何具体势对目标材料的可靠性。

## 5. 维护、复核与排错

在安装目录执行以下命令，保留版本和测试结果。仅 Git 克隆的目录可用 `git rev-parse HEAD` 记录提交号。用 ZIP 安装时可记录 ZIP 的 SHA-256。

```powershell
.\.venv\Scripts\python.exe -m pip freeze > packages.txt
.\.venv\Scripts\python.exe -m unittest -v
```

```sh
.venv/bin/python -m pip freeze > packages.txt
.venv/bin/python -m unittest -v
```

`OK (skipped=...)` 表示有可选后端未覆盖，明细见测试行中的 `skipped`。安装脚本的 `--check` 只复核现有环境，不安装依赖。`--check` 与 `--offline` 不能同时使用。

| 现象 | 处理方法 |
| --- | --- |
| 找不到脚本、双击窗口立即关闭 | 确认已解压全部文件，在安装目录的 PowerShell 用 `.\install.bat` 查看完整错误 |
| 找不到 `venv`、`ensurepip` 或无法创建环境 | 选带这些模块的 64 位 Python 3.10+，检查安装目录写权限和磁盘空间 |
| 下载失败或无对应二进制包 | 检查网络、系统架构和解释器版本。Windows x64 可直接使用完整离线包，集群重新准备匹配的 wheel |
| SHA-256 不符、`Incomplete private runtime` | 停止使用该副本，重新核对可信来源的包与哈希，在全新路径解压。不要跳过校验 |
| `Missing or incomplete .venv` 或迁移后找不到 DLL | 复核基础 Python 是否仍在原位，必要时在最终目录重新安装，避免跨目录复制虚拟环境 |
| 找不到 RMCProfile | 基础版给拟合命令加 `--engine python`，或按上节指定原生可执行文件 |
| 计算完成但退出码为 3 | 打开输出的 `summary.json` 逐段读 `rw_percent`、`passed` 与 `stop_reason`，详见 [操作手册](GUIDE.md) |

**升级**时先保存输入、结果和版本记录。Git 工作区无未提交改动时可用 `git pull --ff-only`，随后重新执行安装脚本和自检。ZIP 版请在新位置完整解压后重新安装。**卸载**时先将需要的实验数据和示例结果另存，再移除该副本的 `.venv`、项目专用 `.python-3.13.17` 以及不再使用的源码和下载包。保留系统 Python 和其他项目的环境。
