# T2Tiling · 有限整数集的平移密铺判定

[English](README.md) · [中文使用手册（v9，PDF）](docs/T2Tiling_zh.pdf) · [测速方法与数据](performance/README_zh.md) · [v11 发布页](https://github.com/qingshu-app/T2Tiling/releases/tag/v11)

这是论文 *Testing integer tilings by counting residues*（v11）的配套 Julia 程序。给定非空有限整数集 A，程序判断是否存在平移集 T，使每个整数都能唯一地写成 a + t，其中 a 属于 A，t 属于 T。加上 `--mod M` 可判定模 M 的循环群中的密铺。所有判定均用精确整数运算。

v11 增加了三种算法的单线程对照实验。判定程序 [`tile.jl`](tile.jl) 与 [v9](https://github.com/qingshu-app/T2Tiling/releases/tag/v9) 逐字节一致，原有手册中的用法仍适用。

| 论文位置 | 仓库内的数据 | 论文附件 |
| --- | --- | --- |
| 第 7.3 节表 1 · 输入顺序、并行和大整数 | [机器整数](performance/samples.csv) · [大整数](performance/big_samples.csv) · [表格行](performance/paper-rows.tex) | [T2Tiling.zip](https://github.com/qingshu-app/T2Tiling/releases/download/v11/T2Tiling.zip) |
| 第 7.4 节表 2 · 窗口搜索、多项式除法和余数计数 | [逐次计时](performance/prior_samples.csv) · [统计汇总](performance/prior_summary.csv) · [表格行](performance/prior_rows.tex) | [T2Tiling-comparison.zip](https://github.com/qingshu-app/T2Tiling/releases/download/v11/T2Tiling-comparison.zip) |

## 比较两个素数幂阶相同的集合

进入 [`tile.jl`](tile.jl) 所在目录，用 64 位 Julia 运行。测试和实验使用 Julia 1.13.5。判定程序只用 Julia Base，测试和测速只需标准库。

```sh
julia --threads=4,0 tile.jl --complement 0 1 2 12 13 14
julia --threads=4,0 tile.jl --details 0 1 2 4 5 6
julia --threads=4,0 tile.jl --mod 36 --details --file examples/positive.txt
```

```text
YES | m=6 | S={3,8} | N=24 | B_size=4 | B={0,3,9,18}
NO | m=6 | S={3,8} | failed=T2 | d=24 | R=18
NO | m=6 | M=36 | S={3,8} | N=24 | failed=period
```

前两组的素数幂阶同为 3 和 8，区别出现在混合阶 24。第一组能密铺整数，最小可达周期为 24，一个周期内的平移量为 0、3、9、18。第二组在阶 24 的检验和为 18，未通过 `T2`。第三条命令把第一组放到模 36 的循环群中，因 24 不能整除 36 而返回 `period`。如果某个素数的成功层数不足，程序会在更早的 `T1` 阶段结束。

## 输入顺序与文件

省略输出选项时，程序只给出 `YES` 或 `NO`。多组输入可试用[批量示例](examples/batch.txt)。

```sh
julia --threads=4,0 tile.jl --batch examples/batch.txt
julia --threads=4,0 tile.jl --help
```

升序、降序、乱序均可，无需预排序。重复元素只计一次。循环群模式先对 M 取模再去重。程序在输入副本上工作。可比较 [升序文件](examples/positive.txt) 和 [含重复项的乱序文件](examples/unsorted.txt)。

输入使用有符号十进制整数，可超出 64 位。以空格或逗号分隔。文件中 `#` 后是注释。`--file` 读一个可跨行的集合，`--batch` 每个有效行读一组并按原顺序输出。两者均可用 `-` 读取标准输入。正常判定的退出码为 0，输入错误为 2。

## 素数幂搜索（论文第 7.1 节）

程序先平移集合并约去公因子，再根据约化后的直径选择搜索方法。直径能用机器有符号整数表示时，逐层直接求余，部分二次幂模数可用位掩码加速。直径更大时，先用 p 进赋值筛选候选层，再逐层核对余数计数。两条路径均使用提前停止规则。

## 不展开补集也能查询

```julia
include("tile.jl")
using .T2Tiling
A = [0, 1, 2, 12, 13, 14]
r = check_tiling(A)
@assert r.ok && r.period == 24
@assert !tiles(A; modulus=36)
@assert complement(r) == [0, 3, 9, 18]
@assert is_shift(r, -15)
@assert shift_at(r, 1) == 9
@assert shift_at(check_tiling(A; modulus=48), 5) == 33
```

仅在 `r.ok` 为真时查询。`is_shift(r,t)` 判断整数 t 是否为平移量。`shift_at(r,k)` 的序号从 0 开始，按中国剩余定理的数位顺序取值，较小的素数先变化，同一坐标的低位先变化。例中的顺序为 0、9、18、3。序号须小于 N/m，在循环群中须小于 M/m，后续各块依次增加 N。`complement(r)` 仍按数值升序列举，默认上限为 10,000 项。

```sh
julia --threads=4,0 tile.jl --shift-at 1 --is-shift -15 0 1 2 12 13 14
# YES | shift[1]=9 | is_shift[-15]=true
```

失败的集合不输出查询字段。通过的集合若序号越界则报输入错误。批量模式会对每个通过的集合执行同一查询。

## 查询含 2^1999 个平移量的补集

论文第 7.3 节的 `wide+` 正例只有 60 个输入元素，一个周期内却有 2^1999 个平移量。接着在同一 Julia 会话中运行以下代码，即可判断两个整数是否属于补集，并直接访问编号最大的平移量。

```julia
H = big(2)^2000
A = vcat(big.(0:29), 15H .+ (0:29))
r = check_tiling(A)
@assert r.ok && r.period == 30H
@assert is_shift(r, 15*(H-2)) && !is_shift(r, 15H)
@assert is_shift(r, shift_at(r, div(H, 2)-1))
```

## 复核论文与重新测速

| 目的 | 在程序根目录运行 |
| --- | --- |
| 核对两张表与命题 6.1 的编号规则 | `julia --startup-file=no --threads=4,0 reproduce.jl --check` |
| 单独核对表 2 | `julia --startup-file=no --threads=1,0 benchmark_prior.jl --check` |
| 运行第 7.2 节的判定与补集测试 | `julia --startup-file=no --threads=4,0 --check-bounds=yes test/runtests.jl` |
| 运行全套测试并在新目录内重新测速 | `julia --startup-file=no --threads=4,0 reproduce.jl new-run` |

第一条命令先核对表 1 的 3,808 条机器整数记录、924 条大整数记录和命题 6.1 的编号规则，再启动独立的单线程进程，检查表 2 的 441 条计时记录。[独立复核脚本](audit_table.jl) 另查四组共用输入、21 个中位数和九处省略。两张表都要从原始记录重新生成，和存档的 LaTeX 表格行逐字节比对。前两条命令均不重新测速。

如需重新测速，请为最后一条命令指定一个尚不存在的目录。表 1 的结果写入 `new-run/`，表 2 的数据写入 `new-run/comparison/`。耗时随硬件与系统负载变化。

**使用发布页的两份附件时**，请按各自的说明运行。原始 `T2Tiling.zip` 中的脚本只核对表 1。表 2 请在 `T2Tiling-comparison` 目录内运行上面的第二条命令。将两个压缩包解压到同一父目录后，还可在该目录内运行 `julia --startup-file=no --threads=1,0 audit_table.jl ../T2Tiling` 交叉核对。

[本机测试日志](test-results.txt)记录了 25,470 条通过的断言。独立最短环搜索在 4,096 个归一化整数集中找到 211 个密铺集，独立精确覆盖搜索在 8,178 个循环群非空子集中找到 520 个密铺集。[另一个脚本](test/slots.jl)对 125,844 个求和项的阶、模数和带符号权重作了对照。有限检查只覆盖所列范围。

## 致谢

如论文所述，ChatGPT 协助了 Julia 程序的实现和计算核验。
