# gtltcubers

用 Rust 从 Fermi LAT 的 FT1/GTI 和 FT2 文件生成全天 livetime cube。沿用
`dpltcubers` 的命令行、Rust 库、可选 PyO3 接口和按像素分线程的计算方式。
使用 Rust 2024 和内置 CFITSIO 源码构建，需要 C 编译器与 make。

## 编译和运行

在本目录执行以下命令。样例使用参考文件的天顶角上限 90°，程序默认值为 180°。

```sh
cargo build --release
target/release/gtltcubers \
  evfile=../tests/3C279_gti.fits scfile=../tests/sc.fits \
  outfile=target/3C279_ltcube.fits binsz=1 dcostheta=0.025 zmax=90 nthreads=8
```

同一组参数也可以用短选项表示。

```sh
target/release/gtltcubers -e ../tests/3C279_gti.fits -s ../tests/sc.fits \
  -o target/3C279_ltcube.fits -r 6 -t 40 -p 0 -z 90 -n 8
```

- `evfile` 支持含 GTI 扩展的 FT1 或单独的 GTI 文件。可通过 `evtable` 指定读取 DSS 时间引用的扩展，默认 EVENTS。若省略 evfile，需同时给出 `tmin` 和 `tmax`，单位为 Fermi MET 秒。
- `scfile` 默认读取 SC_DATA，可用 `sctable` 更改。两个输入都支持 `@list.txt`，每行一个路径，相对路径从运行目录解析。GTI 会取并集，SC 文件按列表顺序累加，应避免重复覆盖。
- `binsz` 用度表示，按 Fermitools 的规则取满足像素面积要求的最小二次幂 NSIDE，最大为 512。也可用 `order` 直接指定 0 到 9。
- `dcostheta` 给出分箱数 floor(1/dcostheta)，也可用 `thetabins` 直接指定。第 i 个边界为 1 − (i/N)²。只计算 cosθ > 0 的方向。
- `phibins` 默认为 0。正值启用 SCX，方位角折叠至 0–45°。每个像素的 COSBINS 先存放 N 个不区分方位角的值，再依次存放各方位角的 N 个值。
- `zmin` 和 `zmax` 默认分别为 0° 和 180°。`nthreads` 默认为 1，最多使用可用逻辑核数。线程池按 NESTED 像素块动态分配任务，每个像素保持原有的 SC 行累加顺序。
- 默认 `chatter=2`，在交互终端用一条进度条显示所有线程的计算进度、耗时和预计剩余时间。按已处理的 SC 行数和像素数的乘积统计，包含整块跳过的像素，不含读写 FITS 的时间。设置 `chatter=1` 仅显示警告，`chatter=0` 关闭进度和提示。Python 接口也接受该参数。
- 默认 `clobber=yes`，设为 `no` 可以保护已有文件。用 `--help` 查看完整参数。程序直接解析参数，不依赖 ScienceTools 的 PFILES 或交互提示。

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

第二条命令包含完整 3C279 对比。样例 49,152 个像素的 RA、DEC 和 40 个分箱的边界逐项一致。归一化绝对误差为所有分箱的绝对差之和除以参考曝光之和。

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

## Python

```sh
cargo build --release --features python
# macOS 需要给动态库提供 Python 可识别的文件名，Linux 可直接使用生成的 .so
if [ "$(uname)" = Darwin ]; then
  ln -sf libgtltcubers.dylib target/release/libgtltcubers.so
fi
PYTHONPATH=target/release python3 - <<'PY'
import libgtltcubers as gt
gt.ltcube_phi("../tests/sc.fits", "../tests/3C279_gti.fits",
              "target/python_cube.fits", order=6, thetabins=40,
              phibins=0, zmax=90., nthreads=8)
PY
```

切换回不带 python 特性的构建后，需重新启用该特性构建动态库。

## 源码依据

- [gtltcube 入口](https://github.com/fermi-lat/Likelihood/blob/master/src/makeExposureCube/makeExposureCube.cxx) 和 [默认参数](https://github.com/fermi-lat/Likelihood/blob/master/pfiles/gtltcube.par)
- [LikeExposure 的 GTI 交集、权重及 FITS 写入](https://github.com/fermi-lat/Likelihood/blob/master/src/LikeExposure.cxx)
- [Exposure 的 NSIDE 和天顶角筛选](https://github.com/fermi-lat/map_tools/blob/master/src/Exposure.cxx)
- [CosineBinner 的入射角及方位角分箱](https://github.com/fermi-lat/healpix/blob/master/src/CosineBinner.cxx)
