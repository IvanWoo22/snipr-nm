# SNIPR-Nm — 小 RNA 测序分析流程

SNIPR-Nm 是配套小 RNA 丰度和 3′ 端 2′-O-甲基化（Nm）检测方法的高通量测序分析流程。

[English documentation](README.md)

SNIPR-Nm 使用 Cutadapt 去接头，再用 PEAR 合并双端 reads。分析使用 `mirna.exact.tsv` 中与参考序列**完全匹配**的读数，矩阵保留外参和零计数条目。内置 QC 汇总原始 R1/R2、去接头 R1/R2 和合并 reads 的数量、长度及质量。流程需要明确提供参考 FASTA，不预设物种。

## 目录

- [背景：什么是 SNIPR-Nm？](#背景什么是-snipr-nm)
- [目录结构](#目录结构)
- [流程架构](#流程架构)
- [初次安装与配置](#初次安装与配置)
- [更新已安装的流程代码](#更新已安装的流程代码)
- [输入](#输入)
- [运行和资源](#运行和资源)
- [计数定义与输出](#计数定义与输出)
- [QC、磁盘与恢复边界](#qc磁盘与恢复边界)
- [从 counts 检查点重新计数](#从-counts-检查点重新计数)
- [常见问题](#常见问题)
- [参考文献](#参考文献)

## 背景：什么是 SNIPR-Nm？

3′ 端 2′-O-甲基化（Nm）是调控小 RNA 稳定性与功能的重要修饰。植物小 RNA 中广泛存在这一修饰；动物中，piRNA 的末端 Nm 已有充分研究，哺乳动物 miRNA 中也有 Nm 修饰的报道。将小 RNA 的丰度与末端修饰状态结合起来分析，有助于理解它们的生物学作用，这也是 SNIPR-Nm 的出发点。相关研究见 [Tang 等，2025](https://doi.org/10.64898/2025.12.11.693694)。

**为什么需要同时关注丰度和修饰？** 传统 small RNA-seq 的接头连接偏好可能导致 Nm 修饰分子被低估。常规 stem-loop RT-qPCR 可定量特定小 RNA，但单独使用无法判断其末端甲基化状态。这些局限推动了高通量测序方法的发展，以便同时研究多个靶标的丰度与修饰。

SNIPR-Nm 实验方法采用对末端 Nm 敏感的文库设计。原方法论文报告了该方法在小鼠睾丸 piRNA 和 miRNA 中的应用。

测序分析流程可对文库设计和接头兼容的植物、动物小 RNA 及外参进行参考序列计数。具体匹配规则见[计数定义与输出](#计数定义与输出)。

## 目录结构

```text
snipr-nm/
├── SNIPR-Nm.nf             # Nextflow 流程主文件
├── nextflow.config         # 参数与资源配置
├── samplesheet.csv         # 样本表模板，须替换占位路径
├── src/fastq_metrics.cpp   # 原生全文件 QC 与序列计数
├── bin/                    # 输入校验、预处理、计数与报告脚本
│   ├── stage_metrics.py    # 各阶段 QC 与合并 reads 计数
│   ├── mirna_count.pl      # 参考序列匹配
│   ├── checkpoint_tools.py # counts 检查点封存与验证
│   ├── snipr_qc.py         # Python 独立质控脚本
│   ├── fastq2count.pl      # Perl 独立序列计数脚本
│   └── aggregate_qc.py     # 批次 QC 汇总报告
├── scripts/nextflow-local.sh
├── README.md
└── README_zh.md
```

以上列出主要入口；`bin/` 中还包含 Cutadapt/PEAR 调用、紧凑模式文件回收、矩阵导出及 HTML 渲染脚本。参考 FASTA 通过 `--mirna_fa` 自行提供，仓库不附带物种参考。

## 流程架构

流程沿用“去接头 → 双端合并 → 序列计数 → 参考匹配 → 样本汇总”的分析主线。当前版本在各阶段收集 QC，并将合并 reads 的序列计数与 QC 合并为一次扫描：

```text
双端 FASTQ（R1/R2）
    ↓
输入与校验和检查 → raw R1/R2 QC
    ↓
Cutadapt 去接头 → clean R1/R2 QC
    ↓
PEAR 合并双端 reads
    ↓
原生扫描器：序列计数 + merged QC
    ↓
经过验证的 counts 检查点
    ↓
与参考序列完全匹配
    ↓
完全匹配计数矩阵（mirna.exact.tsv）

raw + clean + merged QC → 样本报告 → SNIPR 批次汇总报告
```

需要按步骤续跑时使用 `checkpoint`，需要减少中间文件的磁盘占用时使用 `compact`。两种模式采用相同的计数定义。提供 `--counts_sheet` 可从已验证的计数文件按参考序列重新计数。

## 初次安装与配置

### 1. 安装运行环境

Linux/macOS 用户可使用 Conda；尚未安装时，先按 [Miniforge 官方说明](https://github.com/conda-forge/miniforge#install) 安装与系统架构匹配的版本。已有可用环境可跳过创建步骤。下面固定本流程已验证的主要工具版本：

```bash
conda create -n snipr --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda \
  nextflow=25.10.4 openjdk=21 python=3.12 cutadapt=5.2 pear=0.9.11 \
  perl gzip git
conda activate snipr
```

原生 QC 扫描器还需要 C++17 编译器和 zlib 开发文件，Nextflow 会自动编译并缓存它。按操作系统安装一次即可：

```bash
# Ubuntu / Debian
sudo apt-get update
sudo apt-get install build-essential zlib1g-dev
```

```bash
# macOS：安装 Xcode Command Line Tools，随后完成弹出的安装步骤
xcode-select --install
```

其他 Linux 发行版安装对应的 C++ 编译器及 zlib 开发包。确认环境中的工具可用：

```bash
command -v nextflow java cutadapt pear python3 perl gzip git c++
nextflow -version
java -version
python3 --version
perl -MIO::Uncompress::Gunzip -e 'print "Perl gzip support OK\n"'
```

脚本使用 Python 3.11+ 标准库和 Perl 的 `IO::Uncompress::Gunzip` 模块。安装方式可参考 [Bioconda](https://bioconda.github.io/) 和 [Nextflow 官方文档](https://docs.seqera.io/nextflow/install)。

### 2. 获取代码并准备输入

```bash
git clone https://github.com/IvanWoo22/snipr-nm.git
cd snipr-nm
cp samplesheet.csv my_samples.csv
nextflow run SNIPR-Nm.nf --help
```

编辑 `my_samples.csv`，保留 `sample_id,R1,R2` 表头，在下方填写真实样本名和双端 FASTQ 路径；再准备与研究物种、目标 RNA 及外参相符的参考 FASTA。格式示例和约束见[输入](#输入)。使用上述 Conda 环境时，每次打开新终端先执行 `conda activate snipr`。

### 3. 保存配置并运行

在项目目录新建自己的 `run.config`，替换参考路径，并核对接头是否与文库一致。配置中的相对样本表、参考及输出路径以启动目录为基准：

```groovy
params {
    samplesheet = 'my_samples.csv'
    mirna_fa = '/path/to/reference.fa'
    outdir = 'results'
    adaptor_r1 = 'AGATCGGAAGAGCACA'
    adaptor_r2 = 'GATCGTCGGACTGTAGAA'
}
```

工具在 PATH 中可找到时，无需配置绝对路径；安装在其他位置时，可在 `run.config` 中设置 `params.pear_bin = '/full/path/to/pear'`，其他工具对应 `cutadapt_bin`、`perl_bin`、`py_bin` 和 `cxx_bin`。这些值只填写可执行文件路径。将个人样本表和配置单独保存，可以避免日后更新仓库时反复修改自带文件。

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  -work-dir work -with-trace trace.tsv
```

完成后查看 `results/mirna.exact.tsv` 和 `results/snipr_qc_report.html`。续跑在同一启动目录执行原命令并增加 `-resume`，为 trace 使用新文件名，保留原输入、参数、`work/` 和 `.nextflow/`。资源调整及直接用命令行传参的写法见[运行和资源](#运行和资源)。

<details>
<summary>使用已有环境或离线 Nextflow</summary>

已有环境只需满足上述依赖并将工具加入 PATH。若已有 Nextflow 25.10.4 JAR 位于 `.runtime/nextflow/` 或 `NXF_HOME`，可配置 Java 21 的 `JAVA_HOME`，以 `scripts/nextflow-local.sh` 替代 `nextflow`；该启动器不会安装依赖。升级工具版本后应使用新 work 目录验证，PATH 中工具的版本变化不会自动使 Nextflow 缓存失效。

</details>

## 更新已安装的流程代码

等正在运行的流程结束，保存本地源码修改并激活原运行环境后，执行：

```bash
cd /path/to/snipr-nm
git status --short
git switch main
git pull --ff-only origin main
nextflow run SNIPR-Nm.nf --help
```

若有未保存的源码修改或 Git 提示分支分叉，先处理后再更新；个人样本表、配置和分析数据无需提交。此操作只更新流程代码，依赖变化请看[初次安装与配置](#初次安装与配置)。更新后的续跑仍使用原命令加 `-resume`，保留原输入、配置、启动目录和 work 目录；受代码改动影响的任务可能重新执行。

## 输入

仓库自带的 `samplesheet.csv` 是格式模板。另存为 `my_samples.csv` 后，将占位路径替换为实际输入文件。

CSV 必须包含 `sample_id,R1,R2`，可额外提供 `R1_md5,R2_md5`，对应输入文件本身的 MD5（gzip 数据填写压缩文件的 MD5）。相对路径以 **CSV 所在目录** 为基准；含逗号的路径须按 CSV 标准加引号。空样本表和重复样本 ID 会报错；单个 FASTQ 不可重复用于多个样本或两个 mate。样本 ID 仅允许英文字母、数字、点、下划线、连字符，须以英文字母或数字开头。`Name` 等 ID 保留给输出列名。

```csv
sample_id,R1,R2
S1,/path/to/S1_R1.fastq.gz,/path/to/S1_R2.fastq.gz
S2,/path/to/S2_R1.fastq.gz,/path/to/S2_R2.fastq.gz
```

FASTQ 支持普通文件和 gzip，要求标准四行记录、Phred+33、ACGTN 序列。Cutadapt 检查配对记录；后续计数/QC 检查格式和数量守恒。输入检查记录 SHA256、MD5、大小和修改时间，Cutadapt 前后再次校验输入文件内容。提供预期 MD5 才能将交付方校验值与当前文件比较；未提供时，哈希只能证明流程期间的文件身份，不能证明上游传输已完成。必须等待上传/复制结束后再运行。

参考 FASTA 支持多行序列、大小写及 U→T 标准化；序列须为 ACGTN 且至少 4 nt。保留完整 header、顺序、全部条目和零计数，包括外参。重复名称报错；同序列不同名称分别输出，因此**不能将所有参考行相加当作去重后的匹配 reads 数**。本流程不会自动从混合参考中筛选 miRNA；要只分析 miRNA 和外参，须输入相应参考子集。

## 运行和资源

### 启动与续跑

完成上面的首次运行后，使用原 `run.config`、启动目录、输入和 work 目录续跑；如原命令使用了 profile 或额外命令行参数，也应保留：

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  -work-dir work -resume -with-trace trace.resume.tsv
```

也可以直接在命令行指定输入，启动一轮分析：

```bash
nextflow run SNIPR-Nm.nf \
  --samplesheet my_samples.csv --mirna_fa /path/to/reference.fa \
  --outdir results -work-dir work -with-trace trace.tsv
```

命令行 `--参数` 会覆盖 `run.config` 中对应的 `params` 值。`-c`、`-profile`、`-work-dir`、`-resume` 属于 Nextflow 选项，使用单横线；流程参数使用双横线。开始新批次时，将结果、work 和 trace 放到新的 `analysis/<批次>/` 目录或仓库外，并省略 `-resume`。Git 会忽略 `analysis/`。

### 查看进度和结果

运行时可在另一个终端查看 `.nextflow.log`；正常结束并显示 `SNIPR-Nm completed successfully` 后，查看结果表：

```bash
tail -n 20 .nextflow.log
head -n 5 results/mirna.exact.tsv
head -n 5 results/snipr_qc_data/sample_summary.tsv
```

在浏览器打开 `results/snipr_qc_report.html`：macOS 可用 `open results/snipr_qc_report.html`，有桌面的 Linux 可用 `xdg-open results/snipr_qc_report.html`。远程服务器上可将 HTML 报告和 `snipr_qc_data/` 复制到本机离线查看。若修改了输出目录，请替换上述 `results` 路径。

### 资源配置与参数

| Profile | CPU 预算 | 内存预算 | 任务槽 | Cutadapt / PEAR / compact 线程 |
|---|---|---|---|---|
| `desktop`（默认） | 6 | 10 GB | 6 | 4 / 4 / 4 |
| `workstation` | 8 | 12 GB | 8 | 4 / 4 / 4 |
| `test` | 2 | 6 GB | 4 | 1 / 1 / 1 |

例如，使用 workstation 配置独立启动一轮分析：

```bash
nextflow run SNIPR-Nm.nf -c run.config -profile workstation \
  --outdir analysis/workstation/results -work-dir analysis/workstation/work \
  -with-trace trace.workstation.tsv
```

每个扫描任务使用 1 CPU；默认各 QC process 最多 4 个任务并发，各计数或预处理 process 最多 2 个并发，`test` 会降低 QC 和预处理并发上限。总预算用于单次流程的资源调度预约，不是操作系统强制限额；独立运行的多个流程不共享预算。集群需提供对应 executor 配置，本仓库没有预置 LSF 配置。

| 参数 | 默认 | 含义 |
|---|---|---|
| `--samplesheet` | `samplesheet.csv` | 输入样本表 |
| `--mirna_fa` | 必填 | 小 RNA/外参参考 FASTA |
| `--outdir` | `./results` | 发布目录 |
| `--adaptor_r1` | `AGATCGGAAGAGCACA` | R1 的 3′ 接头 |
| `--adaptor_r2` | `GATCGTCGGACTGTAGAA` | R2 的 3′ 接头 |
| `--cutadapt_opts` | `-O 5 -m 17 -e 0.18 --discard-untrimmed` | 接头修剪和 reads 过滤参数 |
| `--pear_min_ovlp` | `17` | PEAR **`-v`**，最小重叠长度 |
| `--pear_min_length` | `17` | PEAR **`-n`**，最小合并长度 |
| `--pear_memory` | `1G` | PEAR `-y` 的工作内存参数 |
| `--cutadapt_threads` / `--pear_threads` | `4` / `4` | 两步骤线程数 |
| `--qc_sample_reads` | `100000` | 各阶段详细 QC 的前 N 条 reads |
| `--local_cpus` / `--local_memory` | `6` / `10 GB` | 本地调度预算 |
| `--local_queue_size` | `6` | 本地并行任务上限 |
| `--intermediates` | `checkpoint` | 步骤级缓存，或 `compact` 样本内临时文件回收 |
| `--counts_sheet` | 空 | 已验证 counts 的样本表；设置后跳过原始数据预处理与 QC |
| `--count_max_unique` | `1000000` | 哈希内唯一序列阈值；达到时精确溢写，不截断 reads |
| `--qc_max_forks` / `--count_max_forks` | `4` / `2` | 各扫描/计数 process 的并发上限 |
| `--preprocess_max_forks` | `2` | 各预处理 process 的并发上限，并非跨阶段合计 |
| `--compact_threads` | `4` | 紧凑任务内顺序执行的 Cutadapt/PEAR 线程数 |
| `--execution_reports` | `false` | 输出 pipeline_info 下的 trace、report 和 timeline |

每轮选择一个资源 profile。命令行 `--local_cpus`、`--local_memory`、`--local_queue_size` 及工具线程参数可覆盖其默认值。若在独立的 `-c` 文件中覆盖资源，应直接设置 `executor.cpus`、`executor.memory`、`executor.queueSize` 和相应 `process` selector；只在后加载文件中修改 `params.*`，不会重新计算已经求值的配置项。参见 [Nextflow 配置规则](https://docs.seqera.io/nextflow/config)。

两个模式都将 `cutadapt_opts` 解析为参数列表，支持带引号的参数值；不执行 shell 命令替换、变量展开、管道或重定向。改变接头、过滤或 PEAR 参数会改变进入计数的 reads，必须保存运行参数并重新验证。

### 默认 Cutadapt 过滤规则

| 选项 | 含义 |
|---|---|
| `-O 5` | 接头至少有 5 个碱基与 read 对齐 |
| `-m 17` | 去接头后短于 17 nt 的 reads 被丢弃 |
| `-e 0.18` | 接头匹配的最大错误率为 0.18 |
| `--discard-untrimmed` | 丢弃未检测到接头的 reads |

本流程为两个 mate 都提供接头；默认 `--pair-filter=any` 下，任一端触发过滤就丢弃整对。上述默认值不额外启用 `-q` 质量修剪。参见 [Cutadapt 5.2 文档](https://cutadapt.readthedocs.io/en/v5.2/guide.html#filtering-paired-end-reads)。

`--cutadapt_opts` 会替换整串默认选项。命令行应给完整字符串加引号，或在 `run.config` 中设置 `params.cutadapt_opts`；增加 `-q`、`--max-n`、`-M` 等选项时，应同时保留仍需使用的默认规则。

## 计数定义与输出

当合并后 read 的完整序列与参考序列相同时，计入**完全匹配**读数。每个参考条目单独保留一行，包括序列相同的不同条目和零计数条目。

用于查看计数和质控的文件如下。

```text
results/
├── reference_annotations.tsv          # 所有参考名称及序列，含外参
├── mirna.exact.tsv                    # Name, sequence, 各样本的完全匹配计数
├── snipr_qc_report.html               # 内置 SNIPR 汇总报告，可离线查看
├── snipr_qc_data/                     # 样本汇总 TSV、逐阶段 JSON、样本报告
└── S1/
    ├── input_manifest.json
    ├── cutadapt.log / cutadapt.json
    ├── pear.log / pear.json           # pear.json 仅 checkpoint；compact 输出 intermediates.json
    ├── reads.count.tsv.gz             # sequence/count，无表头
    ├── counts.manifest.json           # 可导入检查点、内容摘要、输入/参数与 QC 证据
    ├── S1_qc_metrics.json
    ├── S1_quality_by_pos.json
    ├── S1_length_dist.json
    └── S1_qc_report.html
```

`mirna.exact.tsv` 以制表符分隔，前两列为 `Name` 和 `sequence`，之后每个样本一列。`reads.count.tsv.gz` 每行记录一条合并 read 的唯一序列及其出现次数，尚未按参考匹配。`S1/` 表示一个样本目录。`cutadapt.log`/`cutadapt.json` 用于查看接头命中和过滤保留量，`pear.log` 用于查看合并、未合并及丢弃数量。

`mirna.exact.tsv` 的样本列按样本表顺序排列，参考行按 FASTA 顺序排列。汇总时会检查样本和参考是否齐全。单独匹配参考序列可运行 `perl bin/mirna_count.pl [--header] counts.tsv[.gz] reference.fa`。`fastq2count.pl` 接受 stdin 或一个 FASTQ 路径。

## QC、磁盘与恢复边界

报告区分全文件指标和前 N 条 reads 的详细指标：

| 指标 | 统计范围与含义 |
|---|---|
| reads、bases、长度分布 | raw R1/R2、clean R1/R2、merged 五个文件的全部记录 |
| 平均质量、Q30、GC | 全部碱基；Q30 是 Phred ≥30 的碱基比例，GC 为 (G+C)/全部碱基，分母包含 N |
| 18–25 nt 比例 | 该长度 reads / 全部 reads，分母包含长于 50 nt 的 reads；不代表 miRNA 身份判定 |
| 去接头 / 合并保留率 | clean pairs/raw pairs、merged pairs/clean pairs，见 `snipr_qc_data/sample_summary.tsv` |
| 位置质量、序列冗余、二核苷酸熵、完整接头 motif | 各阶段前 `qc_sample_reads` 条 reads，记录实际样本量，不是随机抽样 |

序列冗余不是 PCR duplication，完整 motif 命中率不等于部分接头残留率。空分母输出 null/NA，QC 不过滤 reads。指标应结合文库设计、RNA 类型及对照解释，不设跨文库通用的合格阈值。

流程核对原始配对数量、Cutadapt 输入和输出数量、PEAR 合并、未合并和丢弃数量，以及序列计数总和。去接头后没有 reads 的样本跳过 PEAR，保留零计数的参考行。

使用 `-resume` 时，更换参考 FASTA 可以复用预处理结果。在 `checkpoint` 模式下，修改 QC 采样数会重新计算指标和计数，并复用已完成的去接头和合并步骤。

`checkpoint` 在 work 目录中保留压缩后的合并 reads，以便按步骤续跑。`compact` 在验证样本的计数和质控结果后删除去接头及合并产生的临时 FASTQ。续跑失败的 `compact` 任务可能重新预处理该样本。为并行合并的所有样本预留 PEAR 未压缩输出所需的空间。

从 FASTQ 新建一轮紧凑模式分析，并保存执行报告：

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  --intermediates compact --outdir analysis/compact/results \
  -work-dir analysis/compact/work --execution_reports true
```

唯一序列数达到 `--count_max_unique` 时，计数会在任务工作目录中写入临时文件，需预留相应磁盘空间。实际内存用量取决于唯一序列数、读长和 QC 采样数。

流程成功结束后再使用批次结果，失败的运行可能留下部分输出。保留 work 目录和 `.nextflow/cache` 以便续跑。更换样本集合时使用新的输出目录。升级 PATH 中的工具后，请使用新的 work 目录验证。

macOS 无容器的 Nextflow trace CPU/RSS 可能缺失，预约内存不代表实测峰值。`--execution_reports true` 生成 `pipeline_info/trace.tsv`、`report.html`、`timeline.html`（每轮覆盖）；如需保留各轮历史，使用新的 outdir 或显式 `-with-trace/-with-report/-with-timeline` 路径。

## 从 counts 检查点重新计数

将以下列保存为 `checkpoints.csv`；相对路径以该 CSV 所在目录为基准：

```csv
sample_id,counts,manifest
S1,/results/S1/reads.count.tsv.gz,/results/S1/counts.manifest.json
S2,/results/S2/reads.count.tsv.gz,/results/S2/counts.manifest.json
```

```bash
nextflow run SNIPR-Nm.nf --counts_sheet checkpoints.csv \
  --mirna_fa updated_reference.fa --outdir analysis/recount/results \
  -work-dir analysis/recount/work
```

导入时会核验 `snipr-counts-v1` 清单、样本标识、文件校验和、序列排序及唯一性、总读数和 QC 完成记录。重计数用已验证的计数文件和指定参考生成新的矩阵。请保留原始 FASTQ，以保存 read ID、质量值和配对信息。

## 常见问题

### 提示找不到输入文件

检查样本表与参考路径，确认文件存在且上传或复制已完成。相对 FASTQ 路径以样本表所在目录为基准。软件路径须指向可执行文件，并确认启动 Nextflow 所用环境可以找到该程序。

### 样本或参考的计数为零

先查看 `cutadapt.json`、`pear.log` 和样本 QC 报告，确认 reads 在哪一步保留或减少。去接头后无 reads 的样本仍会正常输出零计数参考行。某条参考无匹配时，可在 `reads.count.tsv.gz` 中检查该参考的完整序列是否出现。`--outdir` 支持相对和绝对路径，单纯改为绝对路径不能解决任务失败或报告缺失；失败流程可能留下部分发布结果。

### 想增加更多样本

在样本表中追加唯一的样本 ID 及双端文件路径，再从原启动目录、使用原 work 目录，以原命令加 `-resume` 运行。未改变的样本可复用缓存。若删除样本或更换分析集合，建议使用新结果目录，因为旧样本的已发布目录不会自动删除。

### 某一步报错，如何定位和恢复

先看 `.nextflow.log`，再查看失败任务 work 目录中的 `.command.err`、`.command.out` 和 `.command.sh`。根据错误修正输入、依赖或资源问题后，以原命令加 `-resume` 恢复。排查期间保留 work 目录和 `.nextflow/` 缓存，以保存错误现场和可复用结果。

## 参考文献

Tang Y, et al. **A high-throughput methods SNIPR-Nm reveals small RNA methylation ratio.** bioRxiv, 2025（预印本）。[doi:10.64898/2025.12.11.693694](https://doi.org/10.64898/2025.12.11.693694)。实验设计、对照与 Nm 比例的解释请参阅方法论文。
