# pyPGA2

[English](README.md)

pyPGA2 是 PGA v2 的跨平台 Python 实现，用于基于参考序列的质体基因组注释。它通过 BLAST+ 进行相似性搜索，并以 Python 实现输入解析、命中筛选、反向重复区识别、特征重建、GenBank 写入，以及 Perl/Python 语义比较。

安装后的命令为 `pga2`。

## 安装

要求：

- Python 3.12 或更高版本
- [uv](https://docs.astral.sh/uv/)
- BLAST+ 可执行文件：`makeblastdb`、`blastn` 和 `tblastn`

```bash
uv sync
uv run pga2 --help
```

对于已发布的版本，可使用常用 Python 包管理器安装发行包，然后直接运行 `pga2`：

```bash
uv tool install pyPGA2
pga2 --help
```

pyPGA2 不捆绑 BLAST+。请为当前操作系统安装 BLAST+，并将其可执行文件加入 `PATH`，或通过 `--blast-dir` 指定所在目录。

## 参考序列

`-r` 可以接受参考 GenBank 文件所在目录，也可使用两个内置别名。每个别名对应一个具体的质体基因组参考序列，并不是该类群的通用数据库。

| `-r` 取值 | 内置文件 | 物种 | 登录号 | 长度 |
| --- | --- | --- | --- | ---: |
| `ang` | `src/reference/angiosperms/Amborella_trichopoda.gb` | *Amborella trichopoda* | AJ506156.2 | 162,686 bp |
| `gym` | `src/reference/gymnosperms/Zamia_furfuracea.gb` | *Zamia furfuracea* | JX416857.1 | 164,953 bp |

若有分类关系更近的参考质体基因组，应优先使用自定义参考目录：

```bash
uv run pga2 -r path/to/reference_genbank -t path/to/targets
```

在项目源码目录中，可用内置别名快速开始：

```bash
uv run pga2 -r ang -t targets
uv run pga2 -r gym -t targets
```

## 目标输入

`-t` 接受一个包含 FASTA 或 GenBank 文件的目录，文件扩展名不区分大小写。只读取该目录的第一层文件，不会递归读取子目录。

| 输入 | 处理方式 |
| --- | --- |
| FASTA（`.fa`、`.fas`、`.fasta`、`.fsa`） | 每个文件对应一个目标序列。为兼容 PGA v2，多记录 FASTA 仅使用最后一条记录。 |
| GenBank（`.gb`、`.gbf`、`.gbk`、`.genbank`） | 每条记录独立重注释。保留其序列、有意义的记录元数据和 `source` 限定符，并替换原有特征表。 |

对 GenBank 重注释时，pyPGA2 会迁移非空的描述、登录号/版本、关键词、来源、物种、分类、文献、注释、数据库链接和 `source` 限定符。新的序列拓扑始终由 `--form` 控制。

## BLAST 配置

三个 BLAST+ 可执行文件分别按以下顺序解析：

1. `--blast-dir`
2. `PATH`

例如：

```bash
export PATH="/opt/ncbi-blast/bin:$PATH"
uv run pga2 -r ang -t targets --preflight
```

```powershell
$env:Path = "C:\Program Files\NCBI\blast-2.17.0+\bin;$env:Path"
uv run pga2 -r ang -t targets --preflight
```

```powershell
uv run pga2 -r ang -t targets --blast-dir "C:\Program Files\NCBI\blast-2.17.0+\bin"
```

`--blast-dir` 同时支持 Windows 的 `.exe` 名称和 POSIX 的无扩展名可执行文件。

## 运行

不执行搜索，仅验证参考序列、目标输入和 BLAST 发现情况：

```bash
uv run pga2 -r ang -t targets --preflight
```

执行注释并写出 GenBank 结果：

```bash
uv run pga2 -r ang -t targets -o results
```

若输出目录已存在，Rich 终端界面会提示该目录将被替换；只有全部目标都成功完成后，才会原子替换输出目录。运行失败时，原有输出保持不变。

`pga2 annotate ...` 仍作为兼容写法被接受，但不需要添加 `annotate`。

## 并行执行

并行执行是 pyPGA2 相对于 PGA v2 Perl 流程的创新。PGA v2 按顺序执行这些搜索；pyPGA2 在不改变注释和输出语义的前提下，安全地并行调度相互独立的 BLAST 工作。

启动时，pyPGA2 会检测逻辑处理器数。当逻辑处理器不少于 4 个时，每个活跃目标固定获得 4 个 BLAST 槽位：四个参考查询组和反向重复区自比对通过这四个槽位调度，任何时刻该目标最多运行 4 个 BLAST 进程。目标数据库建立仍是前置步骤；注释重建与最终写出仍按确定顺序执行，因此输出稳定可复现。逻辑处理器少于 4 个时，单个目标保持串行。

`--threads`（`-j`）表示希望同时注释的完整目标数量，而不是 BLAST 线程数。pyPGA2 会自动下调请求值，确保每个活跃目标都保有四进程配额。这不是错误或警告；请求被下调时，终端只输出一条 INFO 信息。

| 逻辑处理器 | 请求的 `--threads` | 实际目标并发数 | 单目标 BLAST 并发数 |
| ---: | ---: | ---: | ---: |
| 12 | 3 | 3 | 4 |
| 10 | 3 | 2 | 4 |
| 4 | 2 | 1 | 4 |
| 3 | 3 | 3 | 串行 |

例如，在 12 逻辑处理器机器上，可同时处理 3 个目标：

```bash
uv run pga2 -r ang -t targets -o results --threads 3
```

### 实测提升

在一台 12 逻辑处理器 Windows 机器上，从包含 79 个质体基因组的 QC 数据集中等距抽取 12 个 FASTA 目标，使用内置被子植物参考序列进行注释。纯串行执行耗时 **173.43 s**；固定四槽位并使用 `--threads 3` 后耗时 **61.40 s**，实现 **2.82x** 加速，运行时间减少 **64.6%**。

两次运行产生的 12/12 个 GenBank 文件均无语义差异；每个 GenBank 文件的 SHA-256 哈希值完全一致，`warning.log` 也完全一致。因此，该性能提升不以牺牲 PGA 兼容输出为代价。

## 选项

| 选项 | 默认值 | 含义 |
| --- | --- | --- |
| `-r`, `--reference` | 必需 | 参考 GenBank 目录，或 `ang`、`gym` |
| `-t`, `--target` | 必需 | 目标 FASTA 或 GenBank 目录 |
| `-i`, `--ir` | `1000` | 反向重复区最小长度（bp） |
| `-p`, `--pidentity` | `40` | 遗留的 TBLASTN 蛋白相似度参数 |
| `-l`, `--link` | `Y` | 连接 `rps12` 外显子 |
| `-d`, `--redundancy` | `N` | 保留冗余或假基因 CDS 候选结果 |
| `-q`, `--qcoverage` | `0.5,2.0` | 查询覆盖度警告和筛选范围 |
| `-o`, `--out` | `gb` | 输出目录 |
| `-j`, `--threads` | `1` | 请求的目标并发数；会按处理器容量自动限制 |
| `-f`, `--form` | `circular` | 输出拓扑 |
| `-w`, `--warning` | `warning` | 警告日志前缀 |
| `--blast-dir` | 自动 | BLAST+ 所在目录 |
| `--preflight` | 关闭 | 验证并显示查询组概览，但不运行 BLAST |

为兼容 PGA v2，`--pidentity` 可以接受数值，但实际阈值仍保持 Perl 实现的历史值 40。

## 开发验证

```bash
uv run pytest -q
uv run ruff check src tests
```

要使用真实 BLAST+ 运行本地集成测试，将可执行文件放入 `validation/blast` 或加入 `PATH`，再单独运行该用例。

```bash
uv run pytest -q validation/test_blast_integration.py
```

可选的 Perl/Python 对齐工具会使用调用者提供的参考和目标目录，比较 GenBank 语义及 warning 日志：

```bash
uv run python tests/parity_runner.py --reference reference --target targets --matrix
```

当系统 `PATH` 中没有 Perl 时，可通过 `PGA2_PERL_EXE` 指定系统 Perl 可执行文件。

## 目录结构

```text
src/          生产模块与内置参考 GenBank 文件
tests/        自包含的单元测试和集成测试
validation/   可选的本地 BLAST、Perl 与比较验证资源
```

## 许可证

pyPGA2 延续 GPL-3.0 许可证，并保留对 Xiao-Jian Qu 的 PGA v2.0 实现的署名。
