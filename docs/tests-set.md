# 测试与当前缺口

## 当前状态

- [积分回归目录](../tests/corpora.json)：690 条已验证记录，完整列表见 [passed-tests.md](passed-tests.md)。其中 5 条只有导数采样验证。
- [当前新题](../tests/acceptance-questions.json)：48 题，涵盖积分、导数、化简、六向转换、极限、求和、矩阵与精确算术。
- 新题 192 次普通栈/64 KiB 保护栈运行未出现进程崩溃；完整数学验收尚未完成，不作为整批通过。
- 待处理：部分含参数积分、不完整的参数退化分支、主平方根化简、导数继承定义域、曲线精确像集及部分符号和/矩阵幂。
- 在相同的 SH4 驱动下对比 48 道题，47 项输出保持一致。BC22-I08 的 `integrate((1-cos(x))/x^2,x,0,+infinity)` 由 `undef` 改为 `pi/2`。两端分部积分边界项均为零，余项为狄利克雷积分。相同输出仍可能包含未求出题目。
- 用户报告的 CG50 Address error 与首页功能键卡死仍待当前包的实机复验。

## macOS SH4 专项

在仓库根目录按 [README](../README.md) 构建并运行。测试用例和虚拟机驱动放在 [tests/sh4](../tests/sh4)。一次命令行调用内的表达式共享会话，不同调用使用新虚拟机。

| 范围 | 核对内容 |
| --- | --- |
| [计算与恢复](../tests/sh4/tests.py) | 精确结果、解析深度、矩阵、对数、精度恢复、异常输入、取消、分段加载和连续计算 |
| [菜单与画线](../tests/sh4/driver.cc) | 默认及自定义菜单、功能键切换、选中项、编辑行、反向线段像素与后续运算 |
| [OxfordAQA](../tests/sh4/oxfordaqa.tsv) | P1、P2、FP1、FP2 和应用卷抽样。每题分别检查 `intsteps`、`int`、`simplify(int(...))`，有条件复测单独记录 |
| [CAIE](../tests/sh4/cambridge.py) | 已核对的积分、递推关系和步骤样例 |

评分标准检查以题目中的积分环节为单位。同形比较只检查表达式结构，数值和导数采样不能证明所有分支一致。第一项仅统计已人工标注的关键步骤。样本范围不代表所有年份的整卷覆盖率，也不能推算学生分数。

为对比速度，先在基线工作区生成匹配的 `khicasen.elf`、安装文件和驱动。可在该工作区的 `.build/optimized` 下执行 `gmake -f Makefile -f "$VM_DIR/Makefile" VM_DIR="$VM_DIR" vm`，其中 `VM_DIR` 指向当前仓库的 `tests/sh4`，交叉工具须在 PATH 中，并设置 CASIOLOCAL。用 `--baseline` 指定基线构建目录。两个脚本交替运行两组独立虚拟机，取每题中位数后汇总。积分对照只在两个版本都支持时加 `--steps`。

```bash
python3.12 -B tests/sh4/compare.py --baseline "$BASE_BUILD" --repetitions 5 --csv .build/benchmarks.csv
python3.12 -B tests/sh4/compare_integrals.py --baseline "$BASE_BUILD" --repetitions 3 --csv .build/oxford-speed.csv
```

首次真机复验要从 Cas50 首页分别打开 F1、F2、F3 并退出，再从 F1 切至 F2，用方向键和 EXE 插入命令，最后执行矩阵化简和带限积分。虚拟机中可验证代码路径，物理键盘、实际显示和存储介质仍需真机确认。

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
