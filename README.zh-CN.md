# gtltcubers

[English](README.md) · 简体中文

`gtltcubers` 是用 Rust 实现的 Fermi LAT 全天 livetime cube 生成工具。它根据有效时间区间（GTI）和航天器姿态，统计各个天区在不同入射角下的有效观测时间。

> **非官方声明**　`gtltcubers` 是独立开发的 Rust 项目，实现了 Fermitools 中 `gtltcube` 的功能。本项目与 Fermi-LAT 合作组及 NASA 均无隶属关系，也未获得其背书。

## 用法

以下示例假设 `gtltcubers` 已在 PATH 中。也可以直接使用可执行文件的路径。预编译版本见[下载说明](#下载预编译程序)。

### 从事件文件生成 livetime cube

将 `events.fits` 替换为包含 GTI 的 FT1 事件文件或单独的 GTI 文件，将 `sc.fits` 替换为覆盖观测时间的 FT2 航天器文件。

```sh
gtltcubers evfile=events.fits scfile=sc.fits outfile=ltcube.fits \
  binsz=1 dcostheta=0.025 zmax=90 nthreads=8
```

这条命令使用 8 个线程，生成含 49,152 个 HEALPix 像素和 40 个入射角分箱的 `ltcube.fits`。示例将天顶角上限设为 90°，默认值为 180°。**程序默认覆盖已有输出文件**，如需保护文件，请加上 `clobber=no`。

同一组参数也可以用短选项表示。

```sh
gtltcubers -e events.fits -s sc.fits -o ltcube.fits -r 6 -t 40 -z 90 -n 8
```

### 直接指定时间范围

省略 `evfile` 时，同时提供 `tmin` 和 `tmax`，单位为 Fermi MET 秒。以下命令处理连续的 86,400 秒，时间范围内不再应用事件文件的 GTI 筛选。

```sh
gtltcubers scfile=sc.fits tmin=472098694 tmax=472185094 outfile=day.fits
```

### 常用参数

- `evfile` 支持含 GTI 扩展的 FT1 或单独的 GTI 文件。可通过 `evtable` 指定读取 DSS 时间引用的扩展，默认 EVENTS。若省略 evfile，需同时给出 `tmin` 和 `tmax`，单位为 Fermi MET 秒。
- `scfile` 默认读取 SC_DATA，可用 `sctable` 更改。两个输入都支持 `@list.txt`，每行一个路径，相对路径从运行目录解析。GTI 会取并集，SC 文件按列表顺序累加，应避免重复覆盖。
- `binsz` 用度表示，按 Fermitools 的规则取满足像素面积要求的最小二次幂 NSIDE，最大为 512。也可用 `order` 直接指定 0 到 9。两者只能选一个。
- `dcostheta` 给出分箱数 floor(1/dcostheta)，也可用 `thetabins` 直接指定。两者只能选一个。第 i 个边界为 1 − (i/N)²。只计算 cosθ > 0 的方向。
- `phibins` 默认为 0。正值启用 SCX，方位角折叠至 0–45°。每个像素的 COSBINS 先存放 N 个不区分方位角的值，再依次存放各方位角的 N 个值。
- `zmin` 和 `zmax` 默认分别为 0° 和 180°。`nthreads` 默认为 1，最多使用可用逻辑核数。线程池按 NESTED 像素块动态分配任务，每个像素保持原有的 SC 行累加顺序。
- 默认 `chatter=2`，在交互终端用一条进度条显示所有线程的计算进度、耗时和预计剩余时间。按已处理的 SC 行数和像素数的乘积统计，包含整块跳过的像素，不含读写 FITS 的时间。设置 `chatter=1` 仅显示警告，`chatter=0` 关闭进度和提示。
- 默认 `clobber=yes`，设为 `no` 可以保护已有文件。用 `--help` 查看完整参数。程序直接解析参数，不依赖 ScienceTools 的 PFILES 或交互提示。

## 下载预编译程序

在 GitHub 的 **Releases** 页面选择版本，下载对应平台的 `.tar.gz` 和 `.tar.gz.sha256` 文件。

推送以 `v` 开头的标签（如 `v0.1.0`）时，**Build binaries** 工作流会在四个平台全部构建、测试并通过校验后自动创建 Release，生成发行说明并上传四套文件。推送到 `main` 或手动运行时只生成 Actions Artifacts，可从运行记录下载并解开 ZIP。

| 系统 | x86_64 | ARM64 |
|---|---|---|
| Linux | `gtltcubers-linux-x86_64` | `gtltcubers-linux-arm64` |
| macOS | `gtltcubers-macos-x86_64` | `gtltcubers-macos-arm64` |

在含有 `.tar.gz` 和 `.sha256` 的目录中运行以下命令。示例使用 Apple Silicon 版本，其他平台请替换第一行的名称。

```sh
pkg=gtltcubers-macos-arm64
shasum -a 256 -c "$pkg.tar.gz.sha256"
tar -xzf "$pkg.tar.gz"
export PATH="$PWD/$pkg:$PATH"
gtltcubers --help
```

## 从源码编译

需要支持 Rust 2024 的稳定版 Rust、Cargo、C 编译器和 make。项目使用随依赖提供的 CFITSIO 源码。在仓库根目录执行以下命令。

```sh
cargo build --release --locked
./target/release/gtltcubers --version
```

编译后可将用法示例中的 `gtltcubers` 替换为 `./target/release/gtltcubers`。

## 计算优化

- 对时间有序的 SC 行，沿合并后的 GTI 顺序推进。遇到乱序行时按需重新定位。
- 为每块像素计算方向向量的平均值和最大偏离距离。用点积的误差上界跳过整块不可见的像素，对跨越天顶角边界的块逐像素检查。
- 按折叠角的正切值预先生成分箱边界表，比较投影分量确定方位角分箱。非常接近边界时回退到原有的 atan2 计算，保持舍入行为。

## 输出及验证

输出含 EXPOSURE、WEIGHTED_EXPOSURE、CTHETABOUNDS、GTI 四个二进制表。
对每行 SC，设时长为 T、与 GTI 的重叠时长为 G、LIVETIME 为 L。
普通曝光累加 L × G/T，加权曝光再乘 L/T。无需额外筛除 IN_SAA。
每个并行任务用临时 f64 缓冲区同时累加普通和加权曝光，处理完当前像素块的所有 SC 行后，才舍入一次并写回全局 f32 数组。FITS 的 COSBINS 仍用单精度 E 格式。每个活动任务的缓冲区大小为 16 × 块内像素数 × thetabins × (1 + phibins) 字节。默认配置下每块 256 个像素，约 160 KiB，8 个并行任务约 1.25 MiB。

```sh
cargo test --release
cargo test --release -- --include-ignored --nocapture
```

第二条命令包含完整 3C279 对比，需要在仓库外的 `../tests/` 目录中提供 `sc.fits`、`3C279_gti.fits` 和 `3C279_ltcube.fits`。样例 49,152 个像素的 RA、DEC 和 40 个分箱的边界逐项一致。归一化绝对误差为所有分箱的绝对差之和除以参考曝光之和。

| 扩展 | 平均绝对差（秒） | 最大绝对差（秒） | 归一化绝对误差 |
|---|---:|---:|---:|
| EXPOSURE | 0.04836 | 0.96875 | 4.45 × 10⁻⁷ |
| WEIGHTED_EXPOSURE | 0.04291 | 0.953125 | 4.34 × 10⁻⁷ |

参考文件由 gtltsum 合并生成，分段累加可能导致浮点舍入差异。程序保留输入 GTI 的双精度时间，最后一个 STOP 比参考文件晚约 0.000173 秒。完整对比只覆盖 phibins=0，方位角分箱另用合成数据测试。

### 长时间累加和耗时测试

取 3C279 样例像素 18109 的第 35 号角度分箱（从 0 计数），将 17,560 次实际曝光贡献按原顺序重复 40 次，构造固定指向、每行 30 秒的 SC 文件。以 Python math.fsum 为基准，普通曝光约 18,934,502.38 秒。旧版逐次舍入误差为 +33,239.62 秒，新版写入 FITS 后误差为 −0.38 秒，与高精度求和后直接转 f32 一致。这是重复累加压力测试，不能据此推断真实全任务误差。

本机 release 构建，8 线程，使用同一份 3C279 输入，zmax=90、thetabins=40，按三轮交替运行的端到端耗时中位数比较（包括 FITS 读写）。

| order | phibins | 旧版 f32 累加 | 新版 f64 累加 |
|---:|---:|---:|---:|
| 6 | 0 | 4.111 s | 3.176 s |
| 4 | 8 | 1.015 s | 0.999 s |

## 源码依据

- [gtltcube 入口](https://github.com/fermi-lat/Likelihood/blob/master/src/makeExposureCube/makeExposureCube.cxx) 和 [默认参数](https://github.com/fermi-lat/Likelihood/blob/master/pfiles/gtltcube.par)
- [LikeExposure 的 GTI 交集、权重及 FITS 写入](https://github.com/fermi-lat/Likelihood/blob/master/src/LikeExposure.cxx)
- [Exposure 的 NSIDE 和天顶角筛选](https://github.com/fermi-lat/map_tools/blob/master/src/Exposure.cxx)
- [CosineBinner 的入射角及方位角分箱](https://github.com/fermi-lat/healpix/blob/master/src/CosineBinner.cxx)

## 许可证

`gtltcubers` 的原创代码采用 [MIT 许可证](LICENSE)。Fermi-LAT 的版权声明和 BSD 三条款许可证全文见[第三方声明](THIRD_PARTY_NOTICES)。
