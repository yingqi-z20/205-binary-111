# 复核指南

本页记录首次公开时的检查。v0.3.0 的[补充推导与复算边界](priority/followup/CHECKS.md)列出 P10–P16 的检查。v0.2.0 另附[检索记录与新增复算](priority/METHOD.md#checks)，包括 94 个剩余类的重算和三进根的独立小例子。

[返回综述](README.md) · [区间筛选的数学依据](205/hilo.md) · [总稿的核查范围](research205/README.md) · [续研的核查范围](research205-next/README.md)

**先区分两件事。** 排除到 $2^{54}$ 的依据是归档时已完成的计算、程序和分段证明。公开前再次检查了记录、筛表、样本和部分独立枚举。此次没有从头重跑 $2^{54}$ 的全部筛选，也没有重算完整的深层稀疏树。程序能核对的有限断言不能代替一般证明的审读。

## 快速检查

下载完整仓库后，在根目录使用 Python 3.10 或更高版本运行。无需第三方库，保留断言，不要加 `-O`。

```sh
python3 -B verify.py
python3 -B priority/verify.py
python3 -B priority/check_examples.py
python3 -B priority/followup/verify.py
```

后三行分别核对首轮表、首轮例子以及第二轮 70 项映射和两项分类。[入口脚本](verify.py)核对首页的四个二进制例子，逐个检查 1 至 204 的见证，运行[重复块计算](205/blocks.py)，再检查下列内容。

- 在缩小的参数下，逐项核算 $2^{20}$ 个偶数指数的高位筛选和各层计数。
- 核对 16 份批次日志的参数、分段、首轮计数、极端样本及汇总值。最后一轮应为 `no512 = 0`。
- 重算[傅里叶整数证书](research205-next/checks/fourier.txt)、[835 个区间的覆盖](research205-next/checks/check_cover.txt)及[余数构造示例](research205-next/checks/mask_cover.txt)。最后一项有六个小模数全查和三个大实例抽查。

若要检查下载的文件是否与本版一致，可在未经修改的仓库根目录运行 `shasum -a 256 -c SHA256SUMS`，Linux 也可用 `sha256sum -c SHA256SUMS`。清单覆盖本版跟踪文件，清单自身除外。

## 公开前还执行了哪些检查

### 区间和指数形状

下列命令均在仓库根目录运行。涉及 GMP 的 C++ 命令需要 64 位的 GMP 及其 C++ 接口，编译器需支持 C++17 和无符号 128 位整数。如果 GMP 安装目录不在默认搜索路径，请增加对应的 `-I` 和 `-L` 参数。

```sh
mkdir -p build
c++ -std=c++17 -O3 -pthread 205/hilo.cpp -lgmpxx -lgmp -o build/hilo
./build/hilo 20 16 11 18 1
python3 -B 205/check_hilo.py --complete
c++ -std=c++17 -O3 -pthread 205/audit_leads.cpp -lgmpxx -lgmp -o build/audit_leads
./build/audit_leads > build/audit.log
diff -u 205/audit_leads.log build/audit.log
python3 -B 205/check.py --complete --depth 3
```

- C++ 小规模运行与 Python 逐项核算得到相同的 49,356 个首尾筛选通过数、6 个最低 128 位通过数和 0 个最低 192 位通过数。
- 16 批覆盖 $0\le i\bmod 2^{18}<2^{18}$，其中 $m=2(i+1)$。脚本重新算出首轮 55,403 个种子和 67,681,576,758 行，再核对各批记载的样本。后轮总数来自[日志汇总](205/checkpoints/hilo-audit.txt)，不能据此声称重新检查了每个指数。
- [独立区间算法](205/audit_leads.cpp)逐项检查两张高位表，共 2,147,233,088 个位置。输出与[原始记录](205/audit_leads.log)逐字节一致。第一张用于 $2^{54}$ 区间，第二张用于尚未完成的扩展。
- [奇数部分及稀疏树](205/check.py)检查正负方向各 119 组记录，并用直接模幂复算不同树的前三层。这里的 `--complete` 要求日志齐全。完整区间的重算命令在[首尾筛选第四节](205/hilo.md)，深树的参数在[专题复算说明](205/README.md#复算)。重做长枚举时请在副本中保存新输出。

### 乘积中的 1 与计数界

```sh
c++ -O3 -std=c++17 205/fold.cpp -o build/fold
./build/fold 40 > build/fold40.log
diff -u 205/fold40.log build/fold40.log
diff -u 205/fold40-gmp.log build/fold40.log
(cd 205 && python3 -B fold.py && python3 -B deficit.py deficit38.log && python3 -B check800.py)
python3 -B research205/verify.py --moments --seven
```

[分段求和](205/fold.md)的快速枚举重新得到 11 个剩余类，输出与两份存档一致。后续整数检查通过。此次没有重跑 GMP 版的完整枚举。[三位窗口](205/deficit.md)核对了已有记录和后续整数运算。[连续区间上界](205/joint800.md)核对了合并时的有理数端点，全尺度版本另需[外部定理](205/logangles.md)。

总稿的默认检查、五份矩表及七项进位图均通过。图有 17,296,569 个可达状态，能回到零的有 10,521,994 个，内存占用较大。也可只运行 `python3 -B research205/verify.py`。另按[未完成项目记录](205/暂停记录.md)重查了四项进度，均未计入已完成的结论。

## 版本与阅读文件

本版按主题合并 2026 年 12 月 20 日的两组材料及 12 月 25 日的续研稿。正文、证明源码、有限检查程序、证书和有关计算记录可直接查阅。旧归档的嵌套压缩包、未完成计算的中间候选表、探索脚本和本机进程信息未收录。

- 重新编译总稿与四篇短稿，逐页提取文本与存档一致。续研第 01 篇第 10 页的求和下标原来缺少“奇”字，已按 [TeX 源码](research205-next/pair.tex)恢复，合订本对应第 14 页。已重编全部 19 篇及合订本，检查了逐页文本、书签和内部跳转。参考文献保留各稿列出的版本，未逐项独立复证。
- [离线手册](205/研究手册.html)由公开版专题和记录重新生成。使用 Pandoc 3.15 可在根目录运行 `python3 -B 205/reader/build.py`。两卷的重建步骤分别见[总稿说明](research205/README.md)和[续研说明](research205-next/README.md)。
- [两页综述](output/pdf/205-阶段结论.pdf)由 [brief.py](tools/brief.py) 生成。可用 ReportLab 4.4.10 运行 `python3 tools/brief.py`。默认使用 macOS 黑体简体中文字体。其他系统可通过 `CJK_REGULAR`、`CJK_STRONG` 指定中文 TrueType 字体路径，字体集的子字体索引用同名变量后加 `_INDEX` 指定。
