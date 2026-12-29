# 格点上的沙丁鱼

*鱼群在游动，却没有一条鱼真正移动过。*

沙丁鱼元胞自动机（Sardine Cellular Automata，SCA）记录每个格子有没有被鱼群占据。每一步先同时数邻居。邻居数为零时，这一格下一步一定被占据。否则，已占据的格子按方向表发出一个信号，空格不发送。到达同一位置的信号合并。

## 不写代码也能看

解压后双击根目录的 [index.html](index.html)，无需联网。先试 3240 号规则。

- 选择 **Single hole**，逐步观察一个空洞如何扩大。画面四边相接，时间长了会绕回。
- 选择 **Travelling strips**，每步左移一列，第七步回到初态。
- 对照 **One deletion** 与 **Adjacent deletions**。前者一步恢复，后者在两处缺口之间多出一个占据格。
- 直接在格子上拖动可以改初态。输入 1 到 5040 之间的编号并按 **Apply** 可换规则。

第二篇的一维实验可直接打开 [channel.html](channel.html)。先看“19 格断环”，把同一行放在周期环和三种墙之间，再看“两海相接”，比较无限直线上的 12 周期与首尾相接后的 770 周期。

第三篇《黑暗中的九次报数》可直接打开 [dark.html](dark.html)。先比较八次报数相同的两幅图，再听第九次。载入 1417 号规则并选择“最多五次”，可以试到需要临时改变最后一次采样时间的分支。

第四篇《鱼群的几何学》可直接打开 [geometry.html](geometry.html)。对照 3240 和 3234，跳到第 384 步。两张图的空格总数只差 197，却有 248,481 个位置不同。再换成 3240 和 720，看看金色三角形内还剩几处差异。

## 去哪里找结果

| 想看什么 | 文件 |
|---|---|
| 规则的完整编号、等价关系和朝向 | [编号协议](docs/protocol.md) |
| 八邻域的 5040 个等价类 | [正方格目录](catalogues/sq8.csv) |
| 一维、正方格四邻域、三角形、六边形和立方体六面邻域 | [其他小型目录](catalogues/small.csv) |
| 第一篇各项结论和核验程序的对应关系 | [第一篇索引](papers/01/README.md) |
| 第二篇的一维规则、周期图与三类边界 | [第二篇索引](papers/02/README.md) |
| 正传第三篇，单孔报数、最优采样、三孔分类和永久不可分辨的规则 | [第三篇索引](papers/03/README.md) · [六组开放问题](papers/03/questions.md) |
| 正传第四篇，上沿分类、二次增长、反相条纹与共同三角形猜想 | [第四篇索引](papers/04/README.md) · [五个开放问题](papers/04/questions.md) |
| 番外 The Long Way Home，一维环最大周期的上界、三次构造与 3 至 46 格的完整普查 | [实验与证明核验](papers/longwayhome/README.md) |
| 单孔从第 0 步到第 1024 步的完整数据 | [单孔增长](papers/01/data/growth.csv) |
| 5 至 20 列的全部条带状态统计 | [条带周期](papers/01/data/strips.csv) |
| 后续研究方向 | [问题清单](docs/questions.md) |

3240 是编号，正方格八邻域双射族共有 5040 类。标准方向表按邻居数 1 到 8 依次指向东北、北、西北、西、西南、南、东南、东。坐标为行、列，行向下，列向右。左右翻转时需同时翻转方向表、初态及观测坐标。

## 复核实验

在解压后的根目录打开终端。以下是 Windows 下的用法。需要 Python 3.10 或更新版本，其他系统可以将 `py` 换成 `python3`。

```powershell
py -m pip install -r requirements.txt
py -m unittest discover -s tests -v
py reproduce.py
py reproduce.py --full
```

前两项安装 NumPy 并跑基础测试。第三项快速核验，第四项全量重算并比对。全量核验建议预留 2 GB 可用内存。输出保存在新建的 `build/` 子目录，原始数据保持不变。重画插图可执行 `py make_figures.py`。

第二篇另用 `py papers/02/reproduce.py --independent` 重算六份数据，运行 `py papers/02/figures.py` 重画三幅时空图。输出位于 `build/02/`。

第三篇运行 `py papers/03/reproduce.py`。加 `--full` 会重算全部方向表、采样策略并核验三孔分类，需要支持 C++17 的编译器。没有 OpenMP 时可使用 `--full --serial`。运行 `py papers/03/figures.py` 可重建论文中的 14 幅格点小图。

第四篇运行 `py papers/04/reproduce.py` 即可核验分类和条纹归纳证明，只需 Python 标准库。加 `--full` 会用 NumPy 复算十二类规则到第 384 步。加 `--long` 还会调用 C++17 编译器，把共同三角形猜想核验到第 1536 步。安装 ReportLab 后，运行 `py papers/04/figures.py` 可在 `build/04/` 下重画五幅矢量图。

番外使用 `py papers/longwayhome/reproduce.py`。加 `--bound` 重建上界证明中的有限计算，加 `--full` 还会重新枚举全部周期。后两项需要支持 C++17 的 g++，全量普查建议预留 4 GB 可用内存。

请区分无限平面上的有限空洞、整列空洞和有限环面。3240 号规则的单孔最上行恰有 `2t+1` 个空格，第四篇已证明总空格数按二次量级增长。空格占整个传播盒的比例是否收敛仍然未知。最小周期排除 2、5、6 仅适用于列内同色的子系统，二维棋盘格就有周期 2。

模型和最初的问题由人提出，数学探索、证明草稿、代码、实验与写作中有大量 ChatGPT 辅助工作。这里保留可独立核验的计算材料。
