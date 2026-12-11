# MRS-ATO

[English](README.md)

**磁共振波谱采集时间优化**

MRS-ATO 起源于一门 MRS 课程。我想知道，减少采集次数会怎样影响 GABA 编辑波谱的拟合。后来它发展为一个自主信号处理项目，包含有真值的仿真和 Siemens TWIX 回顾性窗口适配器。

## 我想弄清的问题

- 采集窗口缩短后，SNR 和拟合一致性怎样变化？
- 在共同频相参考下，鲁棒配对加权何时比等权和 MSE-inspired 强基线更有用？
- 仿真中观察到的变化，是否也出现在探索性真实数据比较中？

## 处理流程

```text
解析仿真或本地已合并线圈的 Siemens FID
  → 选择采集窗口，保留 ON/OFF 配对
  → 共同频相配准
  → 等权或共享配对加权
  → OFF、ON 和 DIFF 谱
  → 仿真波形投影误差或真实数据的扫描内拟合一致性
```

B3-new 在共同配准后做等权平均。A1 使用共享配对 MSE-inspired 权重。A3 使用共享配对 Huber-inspired 权重，保持原冻结候选。周期约束 A4 和 ESS guard PCARA 以历史消融的形式保留在源码中。本地真实数据比较保留原生 Osprey 流程作为端到端参照。

## 主要结果

我使用了 **160 个开发 realization** 和 **800 个独立仿真 realization**。独立基准对每个 realization 的四档采集窗口运行五种方法，共 **16,000 条方法–窗口评价**。

- 独立仿真的稀疏污染场景中，A3 在四档 NA 将投影 NRMSE 降低了 **9.1–18.6%**，参照为等权平均。
- A3 没有稳定优于 A1。周期约束和 ESS guard 没有显示稳定的增量收益。
- 真实数据适配器在五份 Siemens 采集的 35 个回顾窗中跑通。NA=256 时，五份采集中有四份的 A1 相对自身全量 GABA+MM30 拟合的绝对偏差小于 A3 相对自身全量拟合的偏差。此评价没有证实自研方法优于原生 Osprey。
- 现有证据不支持临床准确性改善或统一缩短扫描时间。

## 运行解析示例

使用 Python 3.12，从源码根目录安装固定的直接依赖。[Windows x64 wheel 锁定文件](requirements-win-py312.txt)记录了发布验证使用的完整依赖集。

```text
python -m venv .venv
# 按当前 shell 的方式激活 .venv。
python -m pip install -r simulation/requirements.txt
python -B -m phase4a.development --smoke --dev configs/phase3b_development.json --settings configs/phase4a_development.json --out work/analytical_smoke
python -B -m examples.plot_analytical_smoke --config configs/phase3b_development.json --smoke work/analytical_smoke --out work/demo_figures
```

每次运行使用新的输出目录。公开示例使用 **4 个解析 realization 和 40 条方法–窗口记录**，展示解析谱、受污染 transient 及其配对权重，以及 smoke 误差。上述主要发现来自另一批独立基准实验。

![干净解析 ON、OFF 与差分谱](examples/figures/01_analytical_spectra.png)

[受污染 transient 与配对权重](examples/figures/02_analytical_pair_weights.png) · [解析 smoke 基准](examples/figures/03_analytical_smoke.png)

## 源码结构

| 路径 | 内容 |
|---|---|
| `simulation/` | 解析 fixture、信号仿真、波形拟合与指标 |
| `phase4a/` | 共同参考配准与共享配对加权 |
| `phase4b/` | 独立实验入口与配对统计汇总 |
| `phase4c/`、`matlab_engine/` | 本地 Siemens 适配、资格核对及拟合接口 |
| `configs/`、`examples/`、`docs/` | 配置、解析图与技术说明 |

## 验证与使用范围

发布验证在全新的 Python 3.12 环境中通过了 **43 项自动测试**和 **40 条解析 smoke**。实际命令、依赖版本与 wheel 哈希另有记录。[复现说明](docs/REPRODUCIBILITY.md) · [技术说明](docs/TECHNICAL_NOTES.zh-CN.md)

完整 Siemens basis 基准和人体数据分析需要另行取得本地材料。真实数据流程依赖已授权的采集和匹配水参考、MATLAB、固定的 Osprey/FID-A，以及单独取得的 LCModel 程序、basis 和 CONTROL。临床准确性和扫描时间建议仍超出这项回顾性研究的证据范围。[依赖与来源说明](docs/DEPENDENCIES.md)

## 许可证

项目源码和随附文档采用 [MIT 许可证](LICENSE)，版权归 Gaoyi Tong（2026 年）。外部工具和材料适用各自的条款。

## 参考与致谢

感谢课程教师和公开方法及工具的研究者。本项目参考了 [Big GABA](https://doi.org/10.1016/j.neuroimage.2017.07.021)、[Osprey](https://doi.org/10.1016/j.jneumeth.2020.108827)、[FID-A](https://doi.org/10.1002/mrm.26091)、[鲁棒谱配准](https://doi.org/10.1002/nbm.4368)及 [LCModel](https://www.lcmodel.com/lcmodel.shtml)。
