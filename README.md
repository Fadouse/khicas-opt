# KhiCAS CG50

Casio fx-CG50 的符号计算程序，基于官方源码；当前版本 **2026a / 1.8.0**，菜单名称 **Cas50**。

- 符号与数值积分、导数、化简、方程求解、矩阵和精确算术。
- `intsteps` 显示 A-Level 常用积分变形、原函数及定积分值，支持向量、换元、分部积分与降幂递推。
- 公式预览直接排版分数、根式、上下标、矩阵、分段条件与微积分符号。程序读取表达式树，无需输入 LaTeX。
- 支持隐式求导、有限求和、复数模与辐角，以及正态、Student t、卡方和 F 分布的常用分位数命令。
- 普通方程、参数方程、极坐标方程的六向转换；极坐标优先显示 `r=…`，参数结果显示 `x(t)=…`、`y(t)=…`。
- 有界积分规则、表达式展开限制、实数定义域与复数分支处理。
- `Li2`、`EllipticF(phi,m)` 等特殊函数；椭圆积分第二参数采用 Legendre 参数 `m`。

仍有未求出积分、参数退化和曲线完整像集缺口，见[当前测试状态](docs/tests-set.md)。主机通过不等于 CG50 实机通过。

菜单图标采用蓝色积分图案。92×64 像素画布中，82×38 的图形位于 `(5,6)`，底部 20 像素留给系统绘制名称。

`ai(integrate(x^2,x,0,1))` 可通过 USB 请求主机 AI，并显示极简步骤和结果。Python 后端、密钥配置与 QEMU 操作见 [AI over USB](tools/vm/README.md#ai-over-usb)。

ESP32-S3 USB Host 固件提供隐藏 AP+STA、NAT 和 HTTPS 配置页；支持双虚拟机 USB/API 往返、CLI 与 GDB 调试。构建和验收入口见 [ESP32-S3 bridge](tools/vm/README.md#esp32-s3-bridge)。QEMU 使用双虚拟以太网，无线关联和实体 USB 尚待实机验证。

## 使用

在输入行或 CAS 计算期间，同时按住 **SHIFT + MENU** 可快速返回主菜单。**不提示、不保存当前会话**。普通 MENU 仍按原流程保存，AC 仍用于中断计算。计算期间每 100 毫秒采样一次组合键，在下一个中断检查点或计算结束时退出。若程序完全卡死，快捷键可能无响应。

```xcas
integrate(x/sin(x)^2,x,pi/4,pi/2)
cart2param(x^2+y^2=4,[x,y],t)
cart2polar(x^2+y^2=4,[x,y],[r,theta])
param2cart([cos(t),sin(t)],t,[x,y])
polar2param(r=1+cos(theta),[r,theta],t)
```

### 阅读公式

在 Cas50 的输入行键入 `intsteps(x*exp(x),x,0,1)`，直接按标有 **G** 的分数键预览积分式。用 EXIT 回到原行，按 EXE 计算。要输入字母 G，使用 ALPHA + G。

按 EXE 后默认用 G 的字号和列表布局显示结果。本例能在一行看到分部积分、原函数和积分值。按 F2 可单看原函数，再按 F2 看积分值 1。直接运行 `intsteps` 时，底栏 F1 处显示步号，从开头按 F1 可直达答案。

多条独立算式能放下时并排显示。放不下时，用 ↑ ↓ 逐条查看，右侧滚动条标出位置。单条长式用 ← → 平移，底部滚动条标出位置。进入下一条时从左端开始。按 G 预览输入和查看计算结果时都可以这样操作。

`sqrt(x)` 和 `x^(1/2)` 在预览中都显示为根号。矩阵始终保留行列结构，同一行的元素之间显示逗号。

| 按键 | 输入与结果预览 |
| --- | --- |
| F1、F2 | 步骤页分别看上一页、下一页。单页分别为自动适配、复制，输入预览复制原式 |
| F3、F4 | 显示 Edit 时进入原编辑器。在公式、文本之间切换 |
| F5、F6 | 缩小、放大。轻按微调，按住连续调节，也可用 − 和 + 微调 |
| 0 | 恢复默认字号和列表布局，回到首条 |
| ↑、↓ | 上一条、下一条。若当前公式过高，先在式内滚动 |
| ←、→ | 左右平移。按 SHIFT 加方向键可跳到最左或最右端 |
| EXIT、AC | 关闭预览 |
| EXE | 输入预览返回原行。结果预览保存完整结果到 `last` 并退出 |

普通整数和小数直接留在控制台。遇到较复杂的结果可按 F4 查阅原始文本。超出排版上限的内容使用原来的显示方式。分页与字号不改变计算值。

### 查看积分步骤

在微积分目录中选择 `intsteps`，也可以直接键入命令。建议使用实数、弧度制和精确分数。比如先输入 `1/2`，最后用 `approx` 查看小数。下例用空闲变量 `res1` 存放结果。

```xcas
res1:=intsteps(x*exp(x),x,0,1)
res1[0]
res1[1]
res1[2]
```

| 本例下标 | 可以看到的内容 | 本例 |
| --- | --- | --- |
| `[0]` | 关键变形、换元或分部积分 | $[xe^x]_0^1-\int_0^1 e^x\,dx$ |
| `[1]` | 一个原函数，书写不定积分时另加常数 | `(x-1)*exp(x)` |
| `[2]` | 有上下限时的积分值 | `1` |

`intsteps` 的返回值是按推导顺序排列的单层列表。换元定义、导数和换元后的积分各占一项。向量积分保留原函数向量和结果向量。执行 `size(res1)` 查看总项数，默认下标从 `0` 开始，`res1[-1]` 取末项。不定积分的末项是一个原函数，定积分的末项是积分结果。若遇到条件式、未求出的积分、无穷或 `undef`，还需核实条件和收敛性。

`intsteps(f)` 默认对 `x` 积分。比如 `intsteps(x^2)` 的末项是 `x^3/3`，答卷写作 $x^3/3+C$。可用 `diff` 检查原函数。只需要结果时输入 `int(f,x)` 或 `int(f,x,a,b)`。

若 `getans` 尚未使用，可以把步骤列表交给自定义函数。以下两次调用分别返回 `x^3/3` 和 `352/15`。

```xcas
getans:=q->q[-1]
getans(intsteps(x^2))
getans(intsteps(x*sqrt(x-2),x,2,6))
purge(getans)
```

### 极坐标面积

用 `x` 表示极角。两曲线相交时，令 `u=sinh(x)`，得到 `u^2-4*u+3=0`。两端的 `u` 分别是 1 和 3，在中间第一条曲线的半径更大。可分别查看半径积分和实际面积。

```xcas
int((4*sinh(x)-2)/cosh(x),x)
res1:=intsteps((((4*sinh(x)-2)/cosh(x))^2-cosh(x)^2)/2,x,asinh(1),asinh(3))
res1[0]
res1[1]
res1[2]
res1[3]
res1[4]
approx(res1[-1])
```

第一条曲线半径的原函数是 `4*ln(cosh(x))-2*atan(sinh(x))`。面积的被积式是两个半径平方差的二分之一。展开后先用 `tanh(x)^2=1-sech(x)^2` 和 `cosh(x)^2=(1+cosh(2*x))/2`，再积分。

按 F2 依次看拆成两个带限积分、分别积分、合并原函数、上限值减下限值和化简后的面积。第一页按 ↓ 看第二个积分，按 ↑ 返回。单个积分内按 ← → 查看全式。这五步依次对应 `res1[0]` 到 `res1[4]`。第 3 步的原函数是 `res1[2]`，第 4 步的端点差是 `res1[3]`，精确面积是 `res1[4]`。

```text
31*x/4-6*tanh(x)+8*sech(x)-sinh(x)*cosh(x)/4
31/4*ln((3+sqrt(10))/(1+sqrt(2)))-7*sqrt(10)/4-3*sqrt(2)/4
```

面积约为 `0.667668683`。

### 矩阵、对数和参数

- `simplify([[x+x,ln(4)],[sqrt(8),sin(x)^2+cos(x)^2]])` 得到 `[[2*x,2*ln(2)],[2*sqrt(2),1]]`。
- `simplify(ln(x^2))` 在实变量模式下得到 `2*ln(abs(x))`。当参数符号未知时，两个对数可能需要保留。
- 题设若给出 `k>0` 和 `a>=2`，依次输入 `assume(k>0)`、`assume(a>=2)`、`intsteps(96/(5*x+k)^2,x,2,a)`，末项为 `96*(a-2)/((10+k)*(5*a+k))`。没有条件时需先判断分母在区间内是否为零。请在空闲变量上设置假设，做完题后用 `purge(k)` 和 `purge(a)` 清除这些假设。

### 其他 A-Level 例题

下列输入可在课后与答卷上的关键步骤对照。正式考试按当季考试局规定准备合规计算器。

| 题型 | 输入 | 本例要点 |
| --- | --- | --- |
| 隐式求导 | `implicitdiff(4*x+y=(x-y)^2,y,x)` | 先写因变量再写自变量。另一拼写是 `implicit_diff(F,x,y)`，可在末尾加 1 至 6 的阶数。需满足局部条件 `F_y!=0` |
| 求和 | `sum((3*r+4)/(r*(r+1))*(1/4)^(r+1),r,1,n)` | 保留首项和尾项，在正整数上使用 |
| 方程 | `solve(x^2-3*x*sqrt(2)+4=0,x)` | 两个实根是 `sqrt(2)` 和 `2*sqrt(2)` |
| 累计频数 | `cumSum([16,32,76,64,12])` | 得到 `[16,48,124,188,200]` |
| 正态概率 | `normal_cdf(28,3.3,23,35)` | 第二个参数填标准差，结果约 0.918 |
| 分位数 | `normal_icdf(0.25)`、`student_icdf(9,0.9)`、`chisquare_icdf(1,0.95)` | 输入左尾累计概率，注意自由度和尾侧 |
| 收敛区间 | `intsteps(4*exp(t*x)*exp(-4*x+8),x,2,+infinity)` | 只有 `t<4` 时有限。在第一屏按 F1 查看末页条件 |

## 化简、求导与资源提示

### 在某一点求导

在 `diff` 里用 `x=2` 指定代入点。程序先把 `x` 当作自变量求导，再代入 2，原有的变量赋值不变。按 G 预览时，竖线右下角会显示代入点。

| 输入 | 含义 | 结果 |
| --- | --- | --- |
| `diff(x^3,x)` | 一阶导函数 | `3*x^2` |
| `diff(x^3,x=2)` 或 `diff(x^3,x,x=2)` | 一阶导数在 2 处的值 | `12` |
| `diff(x^3,x,2)` | 二阶导函数 | `6*x` |
| `diff(x^3,x=3,2)` 或 `diff(x^3,x,2,x=3)` | 二阶导数在 3 处的值 | `18` |

实数弧度制下，`diff(asin(sin(x))+acos(cos(x)),x)` 在 `sin(2*x)=0` 时给出 `undef`，其余位置给出 `sign(cos(x))+sign(sin(x))`。每隔半个 π，恰有一项的左右斜率不同。保留这个条件可以避免把折点算成普通点。输入 `pi/2` 等精确值，避免用小数近似判断折点。

```xcas
diff(asin(sin(x))+acos(cos(x)),x=pi/4)
diff(asin(sin(x))+acos(cos(x)),x=pi/2)
diff(asin(sin(x))+acos(cos(x)),x=3*pi/4)
diff(asin(sin(x))+acos(cos(x)),x=5*pi/4)
```

以上依次得到 `2`、`undef`、`0`、`-2`。手动输入 `simplify(cos(x)/sqrt(1-sin(x)^2)+sin(x)/sqrt(1-cos(x)^2))` 也会保留相同的零分母限制。一般表达式仍应检查原函数的定义域，尤其是曾经约去因式的点。

### 化简

内置化简命令是 `simplify`。例如 `simplify(diff((x+2)^(x+2),x))` 得到 `(x+2)^(x+2)*(ln(x+2)+1)`。实数对数形式要求底数为正。大幂、嵌套变指数和分支不确定的根式会优先保留因式结构。

- `simplify(sqrt(x)*sqrt(1/x))` 对非零实数给出 `sign(x)`，零点未定义。
- `diff(piecewise(x<0,a*x,sin(x)),x)` 在零点仅当 `a=1` 时有导数。检查代入后的嵌套条件可用 `eval(subst(...))`。
- `intsteps(ln(abs(x))/(x*(1+ln(abs(x))^4)),x)` 给出换元与原函数 `atan(ln(abs(x))^2)/2`，在零点两侧分开使用。
- 若结果中仍有 `diff(...)`，说明还有求导步骤未完成。遇到 `Expression too deep or memory full` 或 `CAS resource limit` 时，可拆分长式、减少嵌套或释放无用变量。程序不会把资源限制当作数学结果。

详见[形式化验证与复验命令](tests/formal/README.md)和[SH4 对照结果](docs/tests-set.md)。

## 构建与检查

需要 Python 3.12+、make、SH4 工具链及 `mkg3a`。主机数学测试另需 C++ 编译器、Giac、GMP、MPFR 和 SymPy。

```bash
TOOLS_DIR=/path/to/khicas-toolchain python3 tools/build.py optimized
python3 tools/format-code.py --check
python3 tools/check-signatures.py HEAD
```

构建产物为 `.build/optimized/khicas50.g3a` 和 `khicas50.ac2`，须成对使用。已签名源码可用 `python3 tools/package.py` 打包到 `dist/current/`。

### 在 macOS 上运行大端 SH4 虚拟机

首次构建需要 Xcode 命令行工具和 Homebrew 的 `make gmp libpng glib pixman dtc pkgconf python@3.12 xz`。环境脚本校验下载文件，将工具链放到 `toolchain/macos/`。已有工具链时可直接构建。

```bash
bash tools/setup-macos.sh
python3.12 tools/build.py --vm optimized
python3.12 -B tests/sh4/check_kernels.py --out .build/kernels.json
python3.12 -B tests/sh4/check_simplify.py --out .build/structural.json
python3.12 -B tests/sh4/solve_checks.py --out .build/solve.json
python3.12 -B tests/sh4/check_solve_pressure.py --out .build/pressure.json
python3.12 -B tests/sh4/run.py 'intsteps(x*exp(x),x,0,1)'
python3.12 -B tests/sh4/tests.py
python3.12 -B tests/sh4/assurance.py --corpus .build/corpus.csv
python3.12 -B tests/sh4/history_math.py .build/corpus.csv --out .build/history.csv
python3.12 -B tests/sh4/oxfordaqa.py --out .build/oxford
python3.12 -B tests/sh4/cambridge.py --csv .build/cambridge.csv
python3.12 -B tests/sh4/display.py --out .build/screens
python3.12 -B tests/sh4/school.py
python3.12 -B tests/sh4/quantiles.py
```

求解器的资源上限、形式化结论和未覆盖范围见[求解合约](tests/formal/SOLVE.md)。比较访存布局时可使用[缓存复测说明](tests/sh4/CACHE.md)中的可选 QEMU 插件。

代数、分位数及整卷计算步骤对照需要 SymPy 与 mpmath。详见[测试方法和对照表入口](docs/tests-set.md)。公式字形已随源码提供，构建无需字体工具。分发时请附上 [STIX 字体许可证](assets/STIX-OFL.txt)。

此入口运行实际安装文件，系统按键、屏幕、文件和定时器使用测试实现。完整系统 ROM 的验证入口见 [CG50 QEMU](tools/vm/README.md)。测试驱动和 `.882` 只用于开发。真机只复制同一次构建的 `khicas50.g3a` 和 `khicas50.ac2`，替换前请备份这两个文件。不要覆盖个人脚本、会话和 `FMENU.py`。

## 维护要求

- 代码、测试和文档只维护当前有效内容，不为上一版本保留副本；能精简就精简，能删除就删除，保留核心功能、必要依赖和有效验证。历史由 Git 保存。
- 不做无意义的 smoke test；仅在核心改动关联重点行为时执行必要、最少的测试，通过后不重复扩测。
- 任何有歧义或模糊的要求必须先向用户确认，确认前不得执行相关操作。
- 文档及固定名称的 bench 报告仅在提交前更新；提交和 checkpoint 标签必须使用用户的 OpenPGP 签名。

[源码结构](docs/architecture.md) · [当前变更](docs/changelog.md) · [通过题目](docs/passed-tests.md) · [测试与缺口](docs/tests-set.md) · [上游来源](UPSTREAM.md)
