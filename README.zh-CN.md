# MRS-ATO

[English](README.md) | [简体中文](README.zh-CN.md)

**磁共振波谱采集时间优化（Magnetic Resonance Spectroscopy Acquisition-Time Optimization）**

一项 MRS 扫描究竟需要多少数据，才能得到相对可靠的代谢物估计？

这是我从研究生 MRS 课程延伸出来的个人科研与工程项目。我希望从 GABA 编辑 MEGA-PRESS 数据入手，理解采集时间、波谱质量和代谢物定量之间的关系。

项目并不是为了替代 Osprey 或 LCModel，而是想了解数据量减少时它们的表现，并探索不同的信号平均策略能否在复杂条件下带来帮助。

## 我在做什么

- 在合并线圈与波谱配准之前读取和截取 Siemens TWIX 原始数据。
- 用 Osprey 独立处理每个采集窗口，再通过 LCModel 拟合波谱。
- 比较信噪比、峰宽、模型报告的拟合不确定性，以及与全量采集结果的一致性。
- 研究为什么相近的 SNR 仍可能得到不同的代谢物估计。
- 建立可复现的测试框架，为后续鲁棒加权算法提供对照。

## 处理流程

```text
MRS 原始数据
  -> 保持编辑状态平衡的回顾性子采样
  -> Osprey 预处理与波谱配准
  -> LCModel 波谱拟合
  -> Python 分析与验证
```

MATLAB 负责波谱处理，Python 负责统计分析与图表。完整采集的拟合结果只是比较参考，并非已知真值。

## 当前进度

| 阶段 | 状态 |
| --- | --- |
| 环境、TWIX 读取与原生 Osprey 基线 | 本地已完成 |
| 单受试者采集长度试验 | 本地已完成，探索性 |
| 跨受试者验证 | 下一步 |
| 已知真值的仿真 | 计划中 |
| 鲁棒平均与算法对照 | 计划中 |
| 交互式可视化 | 后续可选 |

初步实验提示，更高的 SNR 并不保证 GABA+ 定量一致。在修改信号处理算法之前，我会先用其他受试者检验这一现象是否具有一致性。

目前尚未直接验证物理 RF 相位循环边界，回顾性子采样采用条件性协议，不能视为经过验证的前瞻性扫描方案。

## 项目文档

- [技术说明与验证计划（中文）](docs/TECHNICAL_NOTES.zh-CN.md)
- [Technical notes and validation plan (English)](docs/TECHNICAL_NOTES.md)

仓库目前先公开项目文档。处理代码正在本地审核，尚未发布可直接运行的版本。

## 数据与依赖

本地试验使用 Big GABA 科研数据、MATLAB R2025b、Osprey 2.9.6（固定开发提交）、Linux/WSL 下的 LCModel 6.3-1R，以及 Python 分析工具。这些第三方软件和数据各有独立的使用条款。

不上传原始人脑数据、派生 TWIX、真实受试者级实验输出和第三方二进制文件。在确认数据再分发权限之前，公开示例将使用合成数据。

## 参考资料

- [Big GABA (Mikkelsen et al., 2017)](https://doi.org/10.1016/j.neuroimage.2017.07.021)
- [Osprey](https://github.com/schorschinho/osprey)
- [鲁棒波谱配准](https://doi.org/10.1002/nbm.4368)
- [GABA 编辑 MRS 时间子采样（2025）](https://doi.org/10.1002/nbm.70097)
- [基于深度学习的质量加权（2026）](https://doi.org/10.1002/mrm.70398)

仅供科研和学习，不用于临床决策。
