# A2-41 Claude 独立查新（2026-12-22 03:2x–03:4x，北京时间）

问题：Z³ 最近邻量子 Heisenberg 铁磁体，固定 S，自发磁化（零场右导数）扣除完整自由磁振子密度后的 T⁴ 系数（Dyson 1956 首个相互作用项）的严格证明。

**结论：未见在先的严格证明或公开宣称。** 最近的两项都明确把 T⁴ 留为开放。

| 来源 | 检索 | 结果 |
|---|---|---|
| OpenAI `openai/math`（全仓目录树 + CONTENTS.md + README，截至 2026-12-20 合并的 12-19 批次） | 关键词 heisenberg/bloch/magnet/ferro/dyson | 相关仅：P（自发磁化，09-24）、Bloch 定律（有限程，10-05）、Bloch 定律首个格点修正（10-05，到 o(β^{-5/2})）、球面磁化律（10-05）。均不含 T⁴ 相互作用项 |
| GitHub 仓库/议题/代码搜索 | Dyson ferromagnet；spin wave interaction Dyson；magnon Dyson T4；Heisenberg ferromagnet magnetization 等 | **Goel, david44hello/paper_heisenberg-ferromagnet-dyson（v201，2026-12-17，Zenodo 10.5281/zenodo.25316904，仅 v1）**：d≥3 自由能两项展开（T^{5/2}+T^{7/2}，即 Dyson 的格点修正）、磁化 Bloch 与 T^{5/2} 律；README 明写 "genuine spin-wave scattering at order T⁵ remains open"、"scattering at T⁴ remains open"。该作者其后至 12-21 的仓库中无后续 Heisenberg/磁振子散射工作。OpenRSI physics-commons 议题无对应题或解 |
| arXiv API（按提交日期倒序） | Heisenberg ferromagnet magnetization；Dyson spin wave；Dyson magnon；spin-wave ferromagnet prove；Bloch law Heisenberg | 最近相关：Klippel 2608.25506（二维自由能首项）；Correggi–Giuliani–Seiringer 1207.4050、1602.00155（自由能首阶）、1604.02548（大 S 自由能一阶相互作用修正上界）；Hofmann 1103.4110、1510.08930（有效场论，非定理）。无 T⁴ 磁化严格结果 |
| Zenodo API | Dyson AND ferromagnet AND magnetization | 仅 Goel 上述记录 |
| Web（extended ×3） | rigorous Dyson T^4 magnetization proof 2026 等 | 同上，无新增 |

备注：外部依赖 P、O 均为 OpenAI 未评审预印本；O 的结论止于 T^{5/2} 修正，P 给自发磁化存在与钉扎输入。稿件的 T⁴ 系数是 Dyson 1956 的物理预言（非原创公式），可主张的是首个严格证明。
