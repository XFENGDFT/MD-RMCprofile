# MD-RMCprofile 安装与部署

[返回首页](README.md) · [数据准备、模拟、精修与判读](GUIDE.md)

**默认创建项目独立的 Conda 环境 `.conda-env`**。基础环境包含 Conda 管理的 Python、NumPy、SciPy 和 pip，支持完整的 MD 模拟和晶格–离子联合精修。程序优先调用已有 Conda。没有 Conda 时，安装器从 conda-forge 取得带 SHA-256 校验的 [micromamba](https://mamba.readthedocs.io/en/latest/user_guide/micromamba.html) 临时创建同格式的环境。程序不会安装全局 Anaconda、执行 `conda init` 或向 `base` 添加计算依赖。

| 环境 | 准备 | 操作 |
| --- | --- | --- |
| Windows x64，联网 | [下载源码 ZIP](https://github.com/XFENGDFT/MD-RMCprofile/archive/refs/heads/main.zip)，完整解压 | 双击 `install.bat`，成功后双击 `run.bat` |
| Windows x64，离线 | 从联网电脑带入下文的 `MD-RMCprofile-Windows-x64-Conda.zip`，无需预装 Python 和 Conda | 完整解压，双击 `install.bat`，再双击 `run.bat` |
| Linux x86_64 / ARM64 | Python 3.10+ 启动安装器，建议优先加载集群的 Conda 模块 | `sh install.sh` 后执行 `sh run.sh` |
| 已有旧版 `.venv` | 在原项目目录更新源码，或将新版完整解压到新目录 | 重新执行安装脚本。旧环境保留，启动器只使用 `.conda-env` |

## 1. Windows 一键安装和验收

1. 完整解压，进入能同时看到 `install.bat`、`install.py`、`md_rmc.py` 和 `windows-x64.txt` 的目录。建议使用普通用户可写的短路径，例如 `D:\Tools\MD-RMCprofile`。安装后不要移动这个目录。
2. 双击 **install.bat**。首次安装会创建 `.conda-env`，按 [Windows 锁定清单](windows-x64.txt) 安装 25 个 Conda 包，含 Python 3.13.17、NumPy 2.5.4、SciPy 1.18.1 和 OpenBLAS。联网版使用 conda-forge，完整离线版自动从本地 `conda-packages` 逐项核验并安装。
3. 检查控制台中的 `Conda Python` 路径。安装器检查 Conda 包记录、解释器前缀、包依赖、库版本，再运行临时的两帧模拟和联合精修。出现 `PASS (python)` 和 `Installation verified` 表示基础自检通过。
4. 双击 **run.bat**，控制台会显示 `Synthetic example` 和一个新的 `mdrmc_demo_*` 目录。查看 `simulation\simulation.csv`、`fit\fit.csv` 和 `fit\summary.json`。无参数启动只计算合成示例。处理实验数据请按[操作手册](GUIDE.md)传入任务参数。

### 检查、激活和运行

启动器直接调用 `.conda-env\python.exe`，为本次运行设置库路径和 `CONDA_PREFIX`。无需手工激活。以下命令在项目目录的 PowerShell 中执行，适用于已装好环境的所有机器。

```powershell
.\install.bat --check
.\.conda-env\python.exe -c "import sys,numpy,scipy; print(sys.prefix,numpy.__version__,scipy.__version__)"
.\run.bat --help
```

如果本机已有 Conda，还可在 Anaconda Prompt 或已经加载 Conda 的 PowerShell 中查看、激活和退出。环境使用目录前缀，即使不同项目副本同名也可以分别管理。

```powershell
conda list --prefix .\.conda-env
conda run --prefix .\.conda-env python demo.py --check
conda activate .\.conda-env
python -c "import sys; print(sys.executable)"
conda deactivate
```

无预装 Conda 的机器也能运行全部基础任务。临时 micromamba 在建环境后释放，不会向系统 PATH 添加 `conda` 命令。可检查 `.conda-env\conda-meta\history` 和各包的 JSON 记录。

### 首次安装的解释器和管理器

`install.bat` 优先复用已建好的项目 Conda 环境。首次安装时，安装器本身可以由本机 64 位 Python 3.10+ 启动。完整离线包自带引导解释器。联网电脑没有可用 Python 时，会通过系统 `curl.exe` 下载 [Python NuGet 包](https://www.nuget.org/packages/python/)，用 `certutil.exe` 比对固定 SHA-256，再用 `tar.exe` 解压到 `.python-3.13.17`。引导解释器只负责安装，计算由项目 Conda Python 执行。

程序先检查 `MD_RMC_CONDA`、`CONDA_EXE` 和 PATH 中的 Conda。若需要指定安装器使用的解释器或已有 Conda 的路径，可在首次运行前设置下列变量。请按本机实际位置替换，可只指定其中一个。`MD_RMC_CONDA` 应指向可执行程序，在 Windows 通常为 `Scripts\conda.exe`。

```powershell
$env:MD_RMC_CONDA = 'D:\Miniforge3\Scripts\conda.exe'
$env:MD_RMC_PYTHON = 'D:\Miniforge3\python.exe'
$env:MD_RMC_NO_PAUSE = '1'
.\install.bat *> install.log
$code = $LASTEXITCODE
Get-Content -Encoding UTF8 .\install.log -Tail 20
if ($code -ne 0) { throw "安装失败，退出码 $code" }
```

## 2. 制作 Windows x64 完整离线包

GitHub 源码 ZIP 不含二进制依赖。用联网电脑上的 Python 3.10+ 在完整源码目录运行下列命令。打包器只需标准库，支持从其他操作系统制作 Windows 包。

```powershell
python .\make_offline.py
Get-FileHash .\MD-RMCprofile-Windows-x64-Conda.zip -Algorithm SHA256
```

成品包含项目源码、文档、测试及以下 27 个原始依赖文件。打包器逐个核对 SHA-256，校验 ZIP 完整性，拒绝覆盖同名文件。新名称可用 `--out D:\Transfer\mdrmc-v2.zip` 指定，父目录必须存在。

| 文件 | 用途及校验值 |
| --- | --- |
| `python.3.13.17.nupkg` | 安装器的引导 Python，校验值见 [install.bat](install.bat) |
| `micromamba-2.10.0-1.tar.bz2` | 无 Conda 时使用的临时环境管理器，校验值见 [install.py](install.py) |
| 25 个 `.conda` 文件 | 计算环境，文件名与 SHA-256 见 [windows-x64.txt](windows-x64.txt) |

离线复制后，先核对 ZIP 的 SHA-256，再完整解压并双击安装。请保留 `conda-packages` 目录。已备齐依赖时，`python make_offline.py --cache D:\Cache\mdrmc` 可完全离线重建 ZIP，缓存目录须直接包含上述文件。已有安装器 Python 的机器还可以从源码目录执行 `.\install.bat --offline D:\Cache\mdrmc`。`--offline` 需要 Conda 包，旧版的 NumPy 和 SciPy wheel 不能代替整套 Conda 依赖。

## 3. Linux 与无外网集群

### 联网安装

若已有源码，从进入项目目录开始。已有 Conda 可在安装前加载。`MD_RMC_PYTHON` 和 `MD_RMC_CONDA` 可分别指定启动安装器的 Python 和 Conda 可执行文件。

```sh
git clone https://github.com/XFENGDFT/MD-RMCprofile.git "$HOME/MD-RMCprofile"
cd "$HOME/MD-RMCprofile"
python3 -V
sh install.sh
sh install.sh --check
sh run.sh
```

Linux 按 [environment.yml](environment.yml) 求解对应平台的依赖。环境路径为 `$PWD/.conda-env`。若需要手动管理，也可在全新副本中运行 `conda env create --prefix "$PWD/.conda-env" --file environment.yml`，然后执行 `sh install.sh --check`。环境文件和固定包清单分别遵循 [Conda 环境文件规范](https://conda.org/learn/ceps/cep-0024/) 和 [Conda 显式包清单](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html)。

### 集群离线安装

在与目标节点相同 CPU 架构、Linux 运行库兼容的联网机器上创建基础环境。分别为 x86_64 和 aarch64 准备包，不能混用。下面的命令从已安装的 conda-forge 环境导出带 SHA-256 的显式清单，下载原始包并逐个核对。只复制包及源码，不复制已有环境目录。

```sh
mkdir -p conda-packages
conda list --prefix "$PWD/.conda-env" --explicit --sha256 > conda-packages/explicit.txt
python3 - <<'PY'
from pathlib import Path
import platform
from install import FORGE, MAMBA, MAMBA_HASH, fetch, locked_packages

dest = Path("conda-packages")
subdir = {"x86_64": "linux-64", "aarch64": "linux-aarch64"}[platform.machine()]
packages = list(locked_packages(dest / "explicit.txt"))
packages.append((f"{FORGE}/{subdir}/{MAMBA}", MAMBA_HASH[subdir]))
for url, digest in packages:
    (dest / url.rsplit("/", 1)[-1]).write_bytes(fetch(url, digest))
PY
```

将源码和 `conda-packages` 传到集群，在节点可见的安装目录使用本地包。此模式使用 `explicit.txt` 指定的实际版本。安装后在计算作业中使用 `sh /实际路径/run.sh` 即可。

```sh
sh install.sh --offline ./conda-packages
sh install.sh --check
.conda-env/bin/python -m unittest -v
```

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

下列命令均在安装目录执行。基础依赖由 Conda 管理，可选后端使用项目环境里的 pip，明确固定已安装的 NumPy 和 SciPy 版本。完整离线包仅含基础依赖。需要扩展时可使用联网源码版，或将额外依赖及其所有兼容 wheel 放入 `--offline DIR` 指定的目录。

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
.\.conda-env\python.exe .\demo.py --check --engine rmcprofile --rmcprofile "$env:RMCPROFILE_DIR\exe\rmcprofile.exe"
```

```sh
export RMCPROFILE_DIR="$HOME/RMCProfile_package"
.conda-env/bin/python demo.py --check --engine rmcprofile --rmcprofile "$RMCPROFILE_DIR/exe/rmcprofile"
```

也可将可执行文件所在目录加入 PATH。`RMCPROFILE_DIR` 指向包含 `exe` 子目录的安装根目录。`--rmcprofile` 指向程序文件本身，不接受 `.bat` 或 `.cmd`。原生程序只负责静态分波计数，MD 样本选择、精修和判定仍由本项目完成。

### NEP 势能与力检查

源码版可用 `.\install.bat --nep` 或 `sh install.sh --nep` 安装 ASE 和 Calorine。没有适配当前平台的预编译包时可能需要 C++ 编译环境，参见 [Calorine 安装说明](https://calorine.materialsmodeling.org/get_started/installation.html)。可以与 `--numba` 合用。

运行 `.\install.bat --check --nep` 或 `sh install.sh --check --nep` 检查模块导入。正式拟合还要自行提供适用的势文件，传入 `--task fit --strategy auto --nep nep.txt`。安装自检没有验证任何具体势对目标材料的可靠性。

## 5. 维护、复核与排错

在安装目录执行以下命令，保留版本和测试结果。仅 Git 克隆的目录可用 `git rev-parse HEAD` 记录提交号。用 ZIP 安装时可记录 ZIP 的 SHA-256。

```powershell
.\.conda-env\python.exe -m pip freeze > packages.txt
.\.conda-env\python.exe -m unittest -v
```

```sh
.conda-env/bin/python -m pip freeze > packages.txt
.conda-env/bin/python -m unittest -v
```

在有 Conda 的机器上，另可执行 `conda list --prefix ./.conda-env --explicit --sha256` 记录 Conda 包。`OK (skipped=...)` 表示有可选后端未覆盖，明细见测试行中的 `skipped`。安装脚本的 `--check` 只复核现有环境，不安装依赖。`--check` 与 `--offline` 不能同时使用。

| 现象 | 处理方法 |
| --- | --- |
| 找不到脚本、双击窗口立即关闭 | 确认已解压全部文件，在安装目录的 PowerShell 用 `.\install.bat` 查看完整错误 |
| 找不到 Conda 或安装器 Python | Windows x64 可直接用完整离线包，Linux 先加载 Python 或 Conda 模块。检查 `MD_RMC_CONDA` 和 `MD_RMC_PYTHON` 指向的可执行文件 |
| 下载失败或无对应二进制包 | 检查网络、系统架构和解释器版本。Windows x64 可直接使用完整离线包，集群重新准备与目标架构匹配的 Conda 包和 `explicit.txt` |
| SHA-256 不符、`Incomplete private runtime` | 停止使用该副本，重新核对可信来源的包与哈希，在全新路径解压。不要跳过校验 |
| `Missing or incomplete .conda-env`、找不到 DLL 或环境记录缺失 | 先看 `conda-meta/history` 和安装日志。确认临时目录、项目目录有写权限且路径足够短。对不完整的环境，建议在新解压的副本中重装，安装器不会清空已有目录 |
| 找不到 RMCProfile | 基础版给拟合命令加 `--engine python`，或按上节指定原生可执行文件 |
| 计算完成但退出码为 3 | 打开输出的 `summary.json` 逐段读 `rw_percent`、`passed` 与 `stop_reason`，详见 [操作手册](GUIDE.md) |

**升级**前保留输入、结果和环境记录。Git 工作区无本地改动时可用 `git pull --ff-only`，随后重新执行安装脚本和 `--check`。已存在的项目 Conda 环境会复用，依赖锁发生变化时请在新目录部署新版本。**卸载**时请先将数据、结果和日志另存。若已在终端激活此环境，先 `conda deactivate`，然后在项目目录执行 `conda env remove --prefix ./.conda-env`。无 Conda 命令的机器可在关闭运行中的程序后，移除当前项目副本的 `.conda-env` 和专用引导目录 `.python-3.13.17`。不要删除系统 Conda、`base`、旧版 `.venv` 或其他项目环境。
