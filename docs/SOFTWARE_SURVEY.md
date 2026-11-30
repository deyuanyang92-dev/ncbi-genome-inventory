# 基因组下载 / 盘点软件调研对比

调研日期：2026-11-30。核实方式标注：**[核实]** = 读了该工具的 README / `--help`；**[记忆]** = 凭记忆，未核实，使用前请复核。

## 1. 对比对象

| 工具 | 版本 / 状态 | 语言 | 核实 |
|---|---|---|---|
| ncbi-genome-download (ngd, kblin) | 1094 星，2026-04 最后推送，Apache-2.0 | Python | README [核实]，选项细节 [记忆] |
| genome_updater (pirovc) | v0.9.0，177 星，2026-10 仍在更新，MIT | Bash（需 bash≥4、awk、bc、parallel、wget 等） | README 和参数表 [核实] |
| NCBI datasets / dataformat | 本机 18.16.0（官方已有 18.41.1），官方维护 | Go 单个二进制 | `--help` [核实] |
| ncbi-acc-download (kblin) | 2024-09 后无更新 | Python | [记忆] |
| genomepy | 多来源（NCBI/Ensembl/UCSC）并处理注释 | Python | [记忆] |
| 本机 ncbi_datasets_v9.3.py | 内部脚本，封装 datasets | Python | 代码 [核实] |
| ncbi-genome-inventory + 新下载模块 | 本仓库，开发中 | Python 标准库 | 本仓库 |

## 2. 功能对照

| 维度 | ngd | genome_updater | datasets | 本机 v9.3 | inventory（目标） |
|---|---|---|---|---|---|
| 数据来源 | FTP assembly_summary | FTP assembly_summary | Datasets API | datasets | Datasets + Entrez + GoaT |
| 类群选择 | 10 个预设大类 + 名称字符串匹配 + taxid | `-g` 大类；`-T` taxid，可用 `^` 排除；可选 GTDB 分类 | taxid / 学名 / 俗名，任意阶元，含下级；`--tax-exact-match` 排除亚种 | 只读 accession 清单 | 任意类群，含下级（目标） |
| RefSeq / GenBank | 选一个 section | `-d` 可同时选 | `--assembly-source` | 无 | 配对去重（目标） |
| 组装等级 | 有 | `-l` | `--assembly-level` | 无 | 有（目标） |
| 参考基因组类别 | 有 | `-c` | `--reference` | 无 | 有（目标） |
| 版本状态 | 无 | `-v latest/replaced/suppressed`（可取历史版本） | `--assembly-version latest/all` | 无 | 有（目标） |
| 日期范围 | 无 | `-D` `-E` | `--released-after/before` | 无 | 有（目标） |
| 排除 atypical / MAG / 多株项目 | 无 | 需自写 `-F` | `--exclude-atypical`、`--mag`、`--exclude-multi-isolate` | 无 | 有（目标） |
| 仅有注释 / 仅模式标本 | 无 | 需自写 `-F` | `--annotated`、`--from-type` | 无 | 有（目标） |
| 每类群保留 N 个最佳 | 无 | `-A rank:N`，按 RefSeq 类别、等级、模式标本关系、日期排序 | 无（`--limit` 只截断） | 无 | 每物种最佳（目标，规则可解释） |
| 自定义条件 | 无 | `-F` awk 表达式，作用于 assembly_summary 列 | `--search` 文本 | 无 | 基于 41 列表的筛选（目标） |
| 质量指标过滤（N50、contig 数、大小、BUSCO） | 无 | 只能经 `-F` 用 summary 里有的列 | 无直接开关 | 无 | 有（目标，缺失值明确处理） |
| 用 SRA / 同标本信息筛选 | 无 | 无 | 无 | 无 | **独有**：HiFi、Hi-C、同标本线粒体基因组 |
| 文件格式 | fasta、gbk、gff、蛋白、rna、report 等 | `-f` 任意 FTP 文件类型（含 genomic.fna.gz、protein.faa.gz、gbff、assembly_report 等） | genome、rna、protein、cds、gff3、gtf、gbff、seq-report；可只取指定染色体 | genome、gbff、gff3 等 | 同 datasets，加重命名、平铺 / 分目录（目标） |
| 增量更新 | 无 | **强项**：版本标签、只下新增 / 更新，报告 | 无 | 靠日志跳过已完成 | manifest + 新增 / 更新 / 被替代报告（目标） |
| 校验 | MD5 | MD5 + gzip 检查 | zip 校验 | md5 | md5 |
| 报告 | metadata-table | `-u` 组装 accession 报告、`-r` 序列 accession 报告、`-p` URL 报告 | `dataformat` 转 TSV | state_summary.tsv | 被过滤原因表（目标） |
| 预览 | `--dry-run` | `-k` | `--preview` | 无 | `--dry-run`（目标） |
| 并行 | `--parallel` | `-t` | 单进程；大批量靠 dehydrated + rehydrate | `--max_tasks` | 有（目标） |
| 重试 / 断点 | 重试 | `-R` 重试批次，`-i` fix 模式 | 有限 | 自动重试 + 状态日志 | 有（目标） |
| 额外产物 | 无 | 可下载 NCBI / GTDB 分类库 | 无 | 无 | 分类（含 WoRMS）、SRA、线粒体基因组、GoaT 在研物种 |
| 安装 | pip / conda | 单个脚本 / conda | 二进制 / conda | 需 conda 环境 | clone 即用 |
| 脚本化 | 命令行 + Python 模块 | 命令行，退出码可选 `-n` | 命令行，JSON Lines | 命令行 | 命令行 + 网页 + Snakefile（目标） |

## 3. 每个工具的强项和短板

- **ngd**：上手最简单，容错好。短板：类群只能靠预设大类加名称匹配，不会展开下级类群；没有日期、版本、排除类过滤；没有增量更新；元数据弱。
- **genome_updater**：过滤和增量更新最成熟。`-A` 的排序规则（RefSeq 类别、等级、模式标本、日期）可借鉴；`-F` 的 awk 表达式很灵活但只能用 assembly_summary 的列，缺质量指标；全靠 Bash，依赖多，难做单元测试。布尔选项在更新时需重复。
- **datasets**：类群解析和元数据最准，过滤开关齐全（atypical、MAG、模式标本、注释），有 dehydrated 下载。短板：没有「每物种取最佳」，没有增量 / 镜像管理；本机版本已落后（18.16.0 vs 18.41.1）。
- **本机 v9.3**：下载、解压、校验、整理的流程可靠，有状态日志；但只能读 accession 清单，没有选择和过滤。
- **inventory**：独有的是 SRA、同标本、线粒体基因组、GoaT。新下载模块的目标是把「选」和「下」连起来。

## 4. 结论与建议

1. 三者能力互补，没有哪个能覆盖全部。目标组合是：**datasets 的类群解析和过滤开关 + genome_updater 的 `-A` 排序和增量更新逻辑 + inventory 独有的 SRA / 同标本 / 线粒体基因组筛选**。
2. 最值得超越的两点：质量指标过滤（N50、BUSCO 等，缺失值必须显式处理，不能静默放行）和「过滤原因表」（别的工具都没有审计输出）。
3. 建议把本机 datasets 升级到当前版本后再做试点（用户可决定，升级是改环境，我不擅自动）。
4. 本表标 [记忆] 的项在写入 README 前须复核。
