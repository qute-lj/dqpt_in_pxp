# PXP iMPS 中的 MPSKit 截断策略

这份笔记整理了 `MPSKit` 和 `MatrixAlgebraKit` 提供的几种截断机制，并且以
`truncerror` 为主线来解释它们在当前 PXP iMPS 工作流里的意义。

## 先分清两个问题

在这个项目里，实际上有两个不同的控制问题：

1. 当 `OptimalExpand` 提议扩展变分子空间时，到底应该保留哪些奇异值？
2. 整个计算在时间演化过程中，应该以多快的速度长到更大的 bond dimension？

这篇文档讨论的是第一个问题。也就是说，这里关心的是“截断策略”本身，而不是
“增长日程表”。

## 内置的几种截断策略

`MPSKit` 直接重导出了 `MatrixAlgebraKit` 的几种截断策略：

- `truncerror(; atol, rtol, p=2)`：保留足够多的奇异值，使得被丢掉的尾部误差
  范数不超过给定预算。
- `trunctol(; atol, rtol, p=2, by=abs)`：按单个奇异值的大小阈值来筛选。
- `truncfilter(f)`：用自定义判据决定保留哪些值。
- `notrunc()`：不做截断。
- `truncrank(k)`：最多保留 `k` 个值。它适合作为硬上限，但不是这份笔记想强调
  的主调参方向。

这些策略可以用 `&` 组合。它表示交集，也就是只有同时满足所有条件的值才会被
保留。

## 为什么这里更应该先看 `truncerror`

对于 PXP iMPS quench，固定 rank 的规则通常太生硬：

- 时间早期的纠缠结构可能很简单，给一个很大的固定 rank 会浪费；
- 时间后期相关子空间可能突然变宽，太小的固定 rank 又会卡得太死；
- 真正有物理意义的量，往往是丢弃尾部的总误差，而不是“刚好保留了几个值”。

因此，把 `truncerror` 当作第一主旋钮更自然。它的思路不是“每一步固定多长几维”，
而是“为了满足误差预算，需要保留多少就保留多少”。

从调参角度看：

- `atol` 大一些：截断更激进，计算更便宜；
- `atol` 小一些：截断更保守，有效 bond growth 更快，计算更贵。

对这个项目，一个合理的第一轮扫描可以是：

- `truncerror(atol = 1e-6)`：更便宜，更激进
- `truncerror(atol = 1e-8)`：比较均衡的起点
- `truncerror(atol = 1e-10)`：更保守，也更耗时

## 在当前 PXP 代码里怎么用

当前 iMPS quench 入口已经支持直接传入 expansion 的截断策略：

```julia
using MPSKit: truncerror

result = PXPDQPT.run_pxp_imps_quench(;
    dt = 0.05,
    steps = 100,
    target_bond_dim = 128,
    expansion_steps = 64,
    expansion_trscheme = truncerror(atol = 1e-8),
    unit_cell = 2,
    initial_perturbation = 1e-10,
    perturbation_seed = 7,
)
```

从概念上说，这里发生的是三件事：

- `OptimalExpand` 先提出一批新的 expansion directions；
- `truncerror(atol = ...)` 决定这批方向里到底值得保留多少；
- 外层时间循环再决定哪些时间步允许调用 expansion。

另外，代码里仍然通过 `target_bond_dim` 保留了一个单独的硬上限，所以即便采用
误差型截断，也不会让 bond dimension 无限制增长。

## 其他策略分别适合什么场景

`trunctol`

当你想直接按“单个奇异值是否高于阈值”来筛选时，用它最直接。它比 `truncerror`
更容易理解，但和尾部总误差的联系没有那么直接。

```julia
using MPSKit: trunctol

trscheme = trunctol(atol = 1e-9)
```

`truncfilter`

当你就是想实验某种自定义筛选规则时再用它。它更像实验工具，不是常规默认项。

`notrunc`

更适合调试或者极小 toy model。对真正的 PXP 实时间演化来说，通常不合适，因为
bond dimension 很容易马上失控。

`truncrank`

它适合当作硬预算，例如你明确只想允许某一步最多保留多少个奇异值。对于当前的
iMPS PXP 场景，更合理的定位是“辅助护栏”，而不是主物理控制参数。

## 对这个仓库的推荐工作流

如果后面继续做 iMPS PXP 大计算，一个干净的起点是：

1. 先选定目标 bond dimension 和 expansion schedule；
2. 把 `truncerror(atol = 1e-8)` 作为第一版 expansion 截断规则；
3. 如果 observables 或 transfer-spectrum 对截断明显过敏，再收紧到 `1e-10`；
4. 如果运行时间明显过高而收益有限，再放宽到 `1e-6`。

这样做的好处是：主调参量始终和“近似误差”绑定，而不是和某个手工规定的固定
rank 增量绑定。
