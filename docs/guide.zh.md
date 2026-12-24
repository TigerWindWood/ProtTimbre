# ProtTimbre 中文使用指南

[首页](../README.md) · [模型配置](models.md) · [指标定义和验证](evaluation.md)

有可靠结构时，可以直接输入 PDB 或 mmCIF。程序从结构中提取蛋白序列，计算序列性质，再把预测的聚集热点映射到三维结构。如果已有实际表达构建的 FASTA，建议同时提供，以核对标签、截短、缺失区段和链编号。大规模候选库也可以先用 FASTA 初筛。

## 安装与首次运行

```bash
git clone https://github.com/TigerWindWood/ProtTimbre.git
cd ProtTimbre
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[benchmark]'
prottimbre doctor
prottimbre assess --fasta examples/proteins.fasta --metadata examples/metadata.tsv -o runs/test
```

建议使用 Python 3.10 至 3.12。示例有四条记录，其中一条序列重复。第二次运行相同命令可验证缓存。示例序列和标签均为人工构造，只用于检查程序。

## 从结构开始

[1CRN 实测示例](../examples/1crn)中，Ile25 与 Cys26 同处一个序列聚集热点，侧链溶剂可及面积分别为 96.61 和 0.00 Å²。结构提供了暴露程度的差别，实际聚集仍需实验验证。

```bash
prottimbre assess --structure model.cif -o runs/one
prottimbre assess --structure structures/ --cache runs/shared.sqlite -o runs/library
prottimbre assess --structure complex.pdb --chain B --fasta construct.fasta -o runs/paired
```

批量输入时，同一目录中每个文件的主文件名应唯一，支持 `.pdb`、`.cif`、`.mmcif` 及其 gzip 压缩版。配对 FASTA 时文件名对应序列 ID。单个文件配单条序列可用不同文件名。多链结构配普通 FASTA 时，使用 `--chain` 指定待评价链。额外的蛋白链仍参与表面积计算。

- `properties.tsv` 每条链一行。重点看 `structure_status`、`coordinate_coverage`、`Na4vSS`、`hotspot_sc_fraction` 和 `buried_by_partners_A2`。
- `residues.tsv` 给出残基编号、聚集热点标记、独立链和组装状态下的溶剂可及面积。可据此区分核心埋藏区、表面暴露区和被其他链遮挡的区域。
- `biophysics.tsv` 用于导入 DesignChord。保留预测来源和实验条件，未运行的性质不会填零。
- `manifest.json` 记录实际启用的模块、预测覆盖、缓存和结果文件校验值。

结构模式只分析第一个坐标模型和文件中现有的蛋白链。请提供需要研究的生物学组装体。程序默认忽略水、脂质、核酸和其他配体。膜蛋白应标记为 `--protein-class membrane`，疏水区可能朝向膜内。只有确认 B 因子列存的是预测置信度时才使用 `--plddt`。若结构缺少残基或侧链，优先复核结构完整性。只有 Cα 坐标时不报告表面积。

## 启用五类性质

默认安装可计算理化性质、序列聚集倾向和结构暴露。NetSolP、DeepSTABp、Stoic 需要另外准备各自的环境和权重，详情见[模型配置](models.md)。复制 `examples/models.json` 为 `config.local.json`，修改为实际安装路径，删除暂时不用的模块。下面以来源生物生长温度 37 °C、裂解液测量情境、拟在大肠杆菌表达的可溶蛋白为例。

```bash
prottimbre doctor --config config.local.json
prottimbre assess --structure structures/ --config config.local.json \
  --protein-class soluble --host ecoli --growth-c 37 --mode Lysate \
  --target-copies 1 --group scaffold_A --pareto --require-all \
  --cache runs/shared.sqlite -o runs/full
```

| 性质 | 输出与判断 |
| --- | --- |
| 可溶性 | NetSolP S 分数，适用于大肠杆菌表达情境，无法直接换算为溶解浓度 |
| 可溶表达 | NetSolP U 综合表达和可溶情况，不能直接换算成 mg/L |
| 聚集倾向 | AGGRESCAN 序列分数与热点的实际表面暴露分别报告，结构部分未采用 Aggrescan3D 原始算法 |
| 热稳定性 | DeepSTABp 给出指定情境下的表观熔点。`--growth-c` 表示蛋白来源生物的生长温度，不能直接用表达诱导温度代替 |
| 寡聚状态 | Stoic 给出单条序列自组装的前三个候选拷贝数，需对照目标状态判断 |

不用统一总分。指定 `--pareto` 时，在参考条件一致且目标拷贝数与首选预测相符的可溶蛋白组中，找出可溶表达、聚集和热稳定性三方面的非支配候选。`front` 表示组内没有其他候选在三项上都不差且至少一项更好。可溶性与可溶表达有重叠，因此前者保留为单独的参考列。结构完整且组装条件可比时，可加 `--aggregation-axis hotspot_sc_fraction` 选择结构暴露指标。

混合蛋白库可参考 `examples/metadata.tsv` 逐条设置条件。其他宿主不套用大肠杆菌表达评分。缺失值、条件不适用和软件执行失败由状态列区分。即使没有实验数据也可以导出预测结果。

## 与 DesignChord 联用

```bash
prottimbre assess --run runs/design --structure runs/design/af3 -o runs/properties
designchord collect -o runs/design --biophysics runs/properties/biophysics.tsv
```

如果只有准备好的 `plan.json`，可先省略 `--structure`。结构准备好后再次运行并复用缓存。输入目录应包含与任务名对应的结构，或 `任务名/任务名_model.cif`。程序只读取设计计划，不会重新提交结构预测。

## 检验结构信息是否提高准确率

对同一批有实验标签的蛋白，按同源家族或亲本骨架分组留出测试集。聚集实验标签用 `job`、`chain`、`label` 三列，发生聚集记为 1。下面的命令仅使用两种评分和标签都存在的行。

```bash
prottimbre benchmark --predictions runs/library/properties.tsv \
  --labels aggregation.tsv --task binary \
  --baseline Na4vSS --score hotspot_sc_fraction -o runs/paired_metrics.json
```

该比较检验序列热点的表面暴露信息对这批样本是否有帮助。不能据此推断其他性质也会提高准确率。对不同单位的连续分数使用 `association`，同单位的熔点预测才适合用 `regression` 计算 MAE 和 RMSE。
