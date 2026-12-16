# T2Tiling · 判断有限整数集的平移密铺

本程序配套论文 *Testing integer tilings by counting residues* 第 5 版。给定非空有限整数集 A，判断能否选择平移集 T，使每个整数恰好写成一个 a + t。可用 `--mod M` 判断循环群中的密铺。全部判定使用整数运算。

[中文使用手册](docs/T2Tiling_使用手册_v4.pdf) · [测速方法与数据](performance/README_zh.md) · [English](README.md)

## 从命令行运行

进入包含 `tile.jl` 的文件夹。程序无需安装第三方包。本机使用 64 位 Julia 1.13.5，以下命令指定 4 个默认工作线程和 0 个交互线程。

```sh
julia --threads=4,0 tile.jl 0 1 2 12 13 14
julia --threads=4,0 tile.jl --details --complement 0 1 2 12 13 14
julia --threads=4,0 tile.jl --mod 36 --details --file examples/positive.txt
julia --threads=4,0 tile.jl --batch examples/batch.txt
julia --threads=4,0 tile.jl --help
```

单组输出 `YES` 或 `NO`。`--details` 显示去重后基数、素数幂和周期或失败信息。`T1` 表示素数幂数量不足，`T2` 表示混合阶检验失败，`period` 表示最小可达周期不能整除指定模数。

### 有序和乱序都支持

升序、降序、乱序均可，无需预排序。重复元素只计一次。循环群模式先对 M 取模再去重。程序在输入副本上工作。可比较 [升序文件](examples/positive.txt) 和 [含重复项的乱序文件](examples/unsorted.txt)。

输入使用有符号十进制整数，可超出 64 位。以空格或逗号分隔。文件中 `#` 后是注释。`--file` 读一个可跨行的集合，`--batch` 每个有效行读一组并按原顺序输出。两者均可用 `-` 读取标准输入。正常判定的退出码为 0，输入错误为 2。

## 不展开补集也能查询

```julia
include("tile.jl")
using .T2Tiling
r = check_tiling([0, 1, 2, 12, 13, 14])
@assert r.ok && r.period == 24
@assert is_shift(r, -15)
@assert shift_at(r, 1) == 9
@assert complement(r) == [0, 3, 9, 18]
```

仅在 `r.ok` 为真时查询。`is_shift(r,t)` 判断整数 t 是否为平移量。`shift_at(r,k)` 的序号从 0 开始，按中国剩余定理的数位顺序取值，较小的素数先变化，同一坐标的低位先变化。例中的顺序为 0、9、18、3。序号须小于 N/m，在循环群中须小于 M/m，后续各块依次增加 N。`complement(r)` 仍按数值升序列举，默认上限为 10,000 项。

```sh
julia --threads=4,0 tile.jl --shift-at 1 --is-shift -15 0 1 2 12 13 14
# YES | shift[1]=9 | is_shift[-15]=true
```

失败的集合不输出查询字段。通过的集合若序号越界则报输入错误。批量模式会对每个通过的集合执行同一查询。

## 复现与核验

```sh
julia --startup-file=no --threads=4,0 reproduce.jl new-run
```

请指定一个新目录。命令会运行穷举检查、混合进位制编号核对、三组测速和统计复算。只检查包内数据与论文表格时运行 `julia --startup-file=no --threads=4,0 reproduce.jl --check`。只测判定时运行 `julia --startup-file=no --threads=4,0 --check-bounds=yes test/runtests.jl`。

[本机测试日志](test-results.txt)记录了 25,470 条通过的断言。独立最短环搜索在 4,096 个归一化整数集中找到 211 个密铺集，独立精确覆盖搜索在 8,178 个循环群非空子集中找到 520 个密铺集。[另一个脚本](test/slots.jl)对 125,844 个求和项的阶、模数和带符号权重作了对照。有限检查只覆盖所列范围。

