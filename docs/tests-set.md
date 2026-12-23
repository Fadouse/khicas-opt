# 测试与当前缺口

## 当前状态

- [积分回归目录](../tests/corpora.json)：690 条已验证记录，完整列表见 [passed-tests.md](passed-tests.md)。其中 5 条只有导数采样验证。
- [当前新题](../tests/acceptance-questions.json)：48 题，涵盖积分、导数、化简、六向转换、极限、求和、矩阵与精确算术。
- 新题 192 次普通栈/64 KiB 保护栈运行未出现进程崩溃；完整数学验收尚未完成，不作为整批通过。
- 待处理：部分含参数积分、不完整的参数退化分支、主平方根化简、导数继承定义域、曲线精确像集及部分符号和/矩阵幂。
- 上述 48 题的验收状态沿用 [acceptance.json](bench/acceptance.json) 所标版本。当前构建的 A-Level 专项独立统计。
- 用户报告的 CG50 Address error 与首页功能键卡死仍待当前包的实机复验。

## macOS SH4 专项

在仓库根目录按 [README](../README.md) 构建并运行。测试用例和虚拟机驱动放在 [tests/sh4](../tests/sh4)。一次命令行调用内的表达式共享会话，不同调用使用新虚拟机。

| 范围 | 核对内容 |
| --- | --- |
| [计算与恢复](../tests/sh4/tests.py) | 精确结果、解析深度、矩阵、对数、精度恢复、异常输入、取消、分段加载和连续计算 |
| [菜单与画线](../tests/sh4/driver.cc) | 默认及自定义菜单、功能键切换、选中项、编辑行、反向线段像素与后续运算 |
| [OxfordAQA](../tests/sh4/oxfordaqa.tsv) | P1、P2、FP1、FP2 和应用卷抽样。每题分别检查 `intsteps`、`int`、`simplify(int(...))`，有条件复测单独记录 |
| [CAIE](../tests/sh4/cambridge.py) | 已核对的积分、递推关系和步骤样例 |
| [跨科真题](../tests/sh4/papers.tsv) | OxfordAQA 2026 年 1 月的十个单元与 Cambridge 2024 年 6 月 9709、9231 各尾号 1 卷。覆盖 189 个大题中的 479 个计算步骤，另列 40 条书面任务 |
| [独立代数验证](../tests/sh4/school.py) | 求和差分恒等式、根集、奇点、开放与闭合端点、实数定义域和反例 |
| [概率分位数](../tests/sh4/quantiles.py) | 用 45 位精度的独立累积分布函数检验屏幕舍入区间，覆盖双尾、无效输入与边界 |
| [公式与按键](../tests/sh4/display.py) | 按 G 走控制台入口，检查输入、光标、`last`、长行及复制。读取 RGB565 帧检查根号、矩阵逗号、积分限及端点顺序、系统状态区和页码。核对原生底栏、缩放长按和边界、重排、分条切换、横向滚动及重复操作时的堆 |
| [真题屏幕回放](../tests/sh4/view_audit.py) | 复现适合自动排版的结果和分步积分各页。逐页检验模式、非空公式、当前页、总页数及按键返回，人工检查代表性画面 |

跨科对照按已识别的计算步骤计数，保留题号、分卷、试卷及评分标准页码、输入、参考式和取值条件。对照程序按符号等价、导数、根集、指定精度或允许区间核对。原题的建模、文字、取舍、证明与画图仍需学生完成。积分专项独立统计，关键步骤按人工标注的整段变形逐项核对，保留换元、积分限和端点差检查。同形只比较结构，数值和导数采样不能证明所有分支一致。样本数不能用于估算整卷得分或全部年份的覆盖率。

为对比速度，先在基线工作区生成匹配的 `khicasen.elf`、安装文件和驱动。可在该工作区的 `.build/optimized` 下执行 `gmake -f Makefile -f "$VM_DIR/Makefile" VM_DIR="$VM_DIR" vm`，其中 `VM_DIR` 指向当前仓库的 `tests/sh4`，交叉工具须在 PATH 中，并设置 CASIOLOCAL。用 `--baseline` 指定基线构建目录。性能脚本交替运行两组独立虚拟机，取每题中位数后汇总。积分对照只在两个版本都支持时加 `--steps`。

```bash
python3.12 -B tests/sh4/compare.py --baseline "$BASE_BUILD" --repetitions 5 --csv .build/benchmarks.csv
python3.12 -B tests/sh4/compare_integrals.py --baseline "$BASE_BUILD" --steps --repetitions 3 --csv .build/oxford-speed.csv
python3.12 -B tests/sh4/paper_audit.py --baseline "$BASE_BUILD" --repetitions 3 --out .build/papers
python3.12 -B tests/sh4/oxfordaqa.py --out .build/oxford
python3.12 -B tests/sh4/view_audit.py --papers .build/papers/papers.json --integrals .build/oxford/oxfordaqa-ms.csv --out .build/screens.csv
```

在独立 Python 环境安装 SymPy 和 mpmath 后运行。打开 `.build/papers/papers.html` 可离线筛选分卷、题号、计算结果与形式差异。页面的试卷和评分标准链接需要联网。每个计算步骤从新会话开始，多行前置命令计入求值开销。性能总和只取旧版和新版都相符的题目，同时报告逐题变化中位数。

试用 `[x^2+2*x+1,3*x^3-7*x+1,sqrt(x^2+1)/(x-1)]`，按 G 后按四次 F6，再按 ↓ 看第二条。按四次 F5 应恢复并排。检查 `intsteps(x^2)` 与显式写出 `x` 的结果相同。核对直接计算、按 G 打开列表原文及重新打开已存结果的公式区。确认 `list[list[1,2,3],4,5]` 保留嵌套结构。对照 README 的极坐标题，首步按 → 看微分项，按 ↓ 看带减号的第二个定积分，按 ↑ 返回，F2 翻至原函数、端点差和面积。检查按住 F5、F6 及按 0 复位。极坐标题的 `size(res1)` 应为 5，`res1[2]` 应为原函数，`res1[3]` 为端点差，`res1[-1]` 和 `res1[4]` 都应等于精确面积。

首次真机复验要从 Cas50 首页分别打开 F1、F2、F3 并退出，再从 F1 切至 F2，用方向键和 EXE 插入命令，最后执行矩阵化简和带限积分。输入 `[[1/2,2],[3^(1/2),pi]]` 后按 G，核对根号、逗号和系统状态行。按 F4 看原文，按 EXIT 确认输入保留。对照 F3 打开的原编辑器检查底栏颜色与字体。无 ROM 虚拟机记录 `PrintMini` 的坐标、配色和文字参数，系统字形和物理键盘仍需真机确认。

## 验收方法

积分检查导数恒等式、原始域、收敛和端点；转换检查代回、分支及完整像集。参数题覆盖退化与不适用规则的反例。精确证明、数值采样、未求出、发散、超时和崩溃分别记录。

主机小栈不是 SH4/MMU 模拟器；主机 RSS 不是计算器 RAM。实际容量以 SH4 链接为准，性能只报告同条件重复测量所得的具体样例结果。

## 固定报告

| 文件 | 内容 |
| --- | --- |
| [acceptance.json](bench/acceptance.json) | 当前新题首测、复测及数学验收状态 |
| [regression.json](bench/regression.json) | 当前保留的独立回归族、实际输出与核验依据 |
| [verification.json](bench/verification.json) | 当前构建、格式、结构及专项检查 |
| [resources.json](bench/resources.json) | SH4 代码区、静态 RAM 和单函数栈帧 |
| [performance.json](bench/performance.json) | 同条件主机与 SH4 样例的交错重复测量 |

报告文件名不带版本或轮次，后续 checkpoint 更新同名文件。测试 ID 标识独立题目；历史报告由 Git 保存。测试执行期间只写 `.build/` 或临时目录，提交前集中更新文档和上述报告。

## 执行

仅选择核心改动直接影响的必要测试，不运行无意义的 smoke test；通过后不重复扩测。运行器位于 `tests/run-*.py`，可用 `make test TEST=tests/所选运行器.py TEST_ARGS="所需参数"` 执行。计算器脚本位于 `tests/device/`。

题库保留独立输入、参考恒等式、拒绝规则及当前未解决题。重复通过快照、一次性生成器、旧 checkpoint 汇总器和候选源码注入已移除；化简探针复用当前源码的共同依赖提取逻辑。题库中的稳定 ID 不代表需要保留同一测试的多份历史版本。
