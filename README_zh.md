# M-CSA 酶–反应物复合物评测

[English](README.md) · [任务目录](docs/cases.md) · [评测判据](docs/methods.md) · [输入格式](docs/inputs.md)

本仓库依据催化机制评测酶–反应物复合物的预测结构，提供来自 Mechanism and Catalytic Site Atlas（M-CSA）的 20 项任务、Python 评测程序，以及 AlphaFold 3、Boltz-2、Chai-1 和 Protenix 的 400 份基线预测。

## 安装

在仓库根目录下，使用 Python 3.12 运行以下命令。

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

Windows 下用 `.venv\Scripts\activate` 激活环境。

## 评测任务

[20 项任务](docs/cases.md)覆盖六大反应类别。每项[任务定义](benchmark/tasks)都规定了相应催化步骤的蛋白装配、反应物组成及份数。程序读取 mmCIF 格式的预测结构。

| 评测项目 | 通过条件 |
| --- | --- |
| 机制 | 所有必需位点均满足指定催化步骤的几何判据。 |
| 物理有效性 | 结构通过立体化学、键几何和空间接触等检查。 |
| 联合 | 同一份结构同时通过以上两项检查。 |

机制检查和物理有效性检查独立进行。通过检查表示结构满足所列几何条件，不能据此确定酶活性。详见[方法与范围](docs/methods.md)。

## 评测单份结构

以下命令列出任务、查询判据，并用仓库自带的文件完成一次评测。

```bash
mcsa-benchmark list-cases
mcsa-benchmark criteria --case 1L7N
mcsa-benchmark evaluate benchmark/predictions/1L7N/M0727_1L7N__AF3__s0.cif --case 1L7N --stage all --json results/1L7N.json
```

评测自己的预测结构时，替换文件路径和任务编号。2GSA 需要指定原子命名方式或提供完整原子映射。具体要求见[原子映射说明](docs/inputs.md)和[批量评测说明](docs/reproduction.md)。

## 复现论文补充表 S3

每个模型对每项任务提供五份预测。[样本清单](benchmark/prediction_manifest400.json)记录文件路径、置信度和排名。仓库已包含全部 400 份结构，请使用尚不存在的输出目录运行以下命令。

```bash
mcsa-benchmark-panel --manifest benchmark/prediction_manifest400.json --data-root . --output results/benchmark20
```

400 份预测中，**176** 份通过机制检查，**162** 份通过物理有效性检查，**90** 份联合通过。可将 `results/benchmark20/` 中的结果与下表核对。

| 输出文件 | 对照数据 |
| --- | --- |
| `summary.json` | [总体通过数](benchmark/baseline_summary.json) |
| `case_models.json` | [80 个任务与模型组合的通过数](benchmark/baseline_counts.csv) |

程序另行汇总 **Top1** 和 **Best of 5**。Top1 取模型置信度排名第一的结构。Best of 5 统计五份候选中是否至少有一份通过对应检查。

## 引用与许可

配套的 Zenodo 数据集包含 200 例模型输入和 4,000 份预测。这里的 20 项任务使用相同的案例编号和预测文件。详见[数据与引用说明](docs/publication.md)。

原创代码和文档适用 [MIT 许可](LICENSE)。其他材料和 AlphaFold 3 输出的条款见[第三方声明](THIRD_PARTY_NOTICES.md)。
