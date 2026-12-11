# 技术说明

[English](TECHNICAL_NOTES.md) | [简体中文](TECHNICAL_NOTES.zh-CN.md) | [首页](../README.zh-CN.md)

## 采集长度研究（Phase 0–2）

课程试点从一份 Siemens Big GABA MEGA-PRESS 采集开始（TE 68 ms、TR 2 s），水参考独立采集。本地流程核对 TWIX header 和 ADC 完整性，在保留原始输入的前提下复制选中的 transient，每个窗口独立执行 Osprey 预处理。全量重放检查数值可复现性。另用 ADC payload 与编辑平衡检查验证缩短窗口的切片，再检查谱参考、差分方向和同长度偏移窗口的稳定性。

采集长度研究采用原生 Osprey RobSpecReg（B0）和冻结的 LCModel 拟合。OFF 谱得到 tCr 和 tNAA。DIFF 谱得到模型定义的 GABA+MM30 和 edited Glx。同一份兼容采集使用固定水校准。物理 RF/接收器相位循环保持 **UNVERIFIED**。只有联合周期整除 32 且持续推进时，32 条候选块才覆盖完整周期。

Phase 2 沿用预先指定的开发组和留出组。本地区分数据可得性、协议兼容、条件验收和拟合资格。窗口敏感性未通过的固定窗仍保留在描述性结果中。主要终点使用技术合格组。统计单位为受试者，重叠前缀和偏移窗口用于评估扫描内敏感性。

| 问题 | 指标 |
| --- | --- |
| SNR 怎样随 NA 变化？ | OFF 和 DIFF 的受试者级对数斜率及平方根参考 |
| GABA+ 有多一致？ | 相对于同一受试者全量拟合的有符号和绝对偏差 |
| 拟合有多稳定？ | 原生相对 %SD、残差、峰宽、失败和质控状态 |
| 窗口位置是否重要？ | 首尾半扫描的配对变化及频率、相位、权重诊断 |

LCModel 原生相对 %SD 是经过取整的模型不确定性估计。重测波动和准确性需要另外的证据。全量采集也存在拟合不确定性。原生振幅适用于受试者内比较。名义代谢物采集时间为 NA × TR，准备和校准时间另计。

## 仿真与算法冻结（Phase 3–4A）

仿真器区分已知生成系数、拟合复波形投影和原生 LCModel 结果。物理基组基准使用另行取得的 Siemens TE68 基组波形与解析 MM30。测试中的固定标定未能推广到各压力条件。公开演示使用解析信号。

共享配准频段为 3.88–4.15 ppm，保留原 ON/OFF 配对编号。B3-new 做等权平均，A1 使用受 MSE 启发的共享配对权重，A3 使用受 Huber 启发的共享配对权重。A3 是冻结候选。A4 和 PCARA 分别保留为历史周期约束和 ESS guard 消融。独立仿真比较中，原生 Osprey 标记为 `B0_SYNTHETIC_LIMITED`。 [算法设计](PCARA_ALGORITHM_DESIGN.zh-CN.md)

## 独立仿真（Phase 4B）

共使用 160 个开发 realization 和 800 个独立 realization。独立基准在四档 NA 上比较五种方法，共 16,000 条方法–窗口组合。主指标为相对于无污染复波形目标的投影 NRMSE。Bootstrap 在同一场景内按整次 realization 重采样，保留方法间和 NA 间的配对。 [统计协议](PHASE4B_STATISTICAL_PROTOCOL.md)

稀疏污染场景中，A3 在四档 NA 下相对 B3-new 的投影 NRMSE 降低 **9.1–18.6%**。A3 未稳定优于 A1。A4 和 PCARA 未带来稳定的增量收益。

## 回顾性真实数据评价（Phase 4C）

本地适配器在逐次配准前导出线圈合并后的 Siemens TWIX FID，保留原配对编号和匹配水参考。B3-new、A1 和 A3 共用配准、后处理，以及同一受试者的 LCModel 基组、CONTROL 和 fixedGauss 设置。原生 Osprey 作为端到端参照。

适配器用于五份采集、35 个回顾性窗口。NA 256 时有四份采集的 A1 相对自身全量 GABA+MM30 拟合的绝对偏差小于 A3 相对自身全量拟合的偏差。该评价验证了流程可以迁移到真实数据，也描述了内部拟合一致性。结果未证明优于原生 Osprey，或支持临床准确性改善及统一缩短扫描时间。

## 复现与发布范围

源码包包含公开测试和 40 条解析预检记录的复现入口。复现完整历史实验需要本地获准使用的 Siemens 采集与匹配水参考、MATLAB R2025b、Osprey 2.9.6 开发提交 `f8ab1e33d9daca3043c66d243a6f670f2478dd9a`、所需 FID-A 函数、LCModel 6.3-1R，以及另行取得的基组和 CONTROL 文件。本地各次运行隔离保存哈希、索引、耗时、版本和失败状态。 [复现命令](REPRODUCIBILITY.md) · [依赖及来源](DEPENDENCIES.md)

## 参考资料

- [Big GABA](https://doi.org/10.1016/j.neuroimage.2017.07.021)
- [Osprey 方法](https://doi.org/10.1016/j.jneumeth.2020.108827)
- [鲁棒波谱配准](https://doi.org/10.1002/nbm.4368)
- [LCModel](https://doi.org/10.1002/nbm.698)
- [相对 CRLB 筛选的局限性](https://doi.org/10.1002/mrm.25568)
- [时间子采样（2025）](https://doi.org/10.1002/nbm.70097)
- [质量感知 transient 加权（2026）](https://doi.org/10.1002/mrm.70398)
