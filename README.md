# gtltcubers

English · [简体中文](README.zh-CN.md)

`gtltcubers` is a Rust implementation of the Fermi LAT livetime cube calculation. It combines good time intervals (GTIs) with spacecraft pointing data to measure how long each sky pixel was observed at each incidence angle.

> **Unofficial project.** `gtltcubers` is an independent Rust implementation of the Fermitools `gtltcube` functionality. It is neither affiliated with nor endorsed by the Fermi-LAT Collaboration or NASA.

## Usage

The examples assume `gtltcubers` is on your PATH. You can also use the path to the executable. See [Download a binary](#download-a-binary) for Linux and macOS packages.

### Create a cube from an event file

Use a filtered FT1 event file or a standalone GTI file for `events.fits`. Supply an FT2 spacecraft file covering the observation period as `sc.fits`.

```sh
gtltcubers evfile=events.fits scfile=sc.fits outfile=ltcube.fits \
  binsz=1 dcostheta=0.025 zmax=90 nthreads=8
```

This writes `ltcube.fits` with 49,152 HEALPix pixels and 40 incidence-angle bins per pixel, using eight threads. The example sets a 90° zenith cut. The default is 180°. **Existing output files are overwritten by default.** Add `clobber=no` to protect them.

The equivalent command with short options is

```sh
gtltcubers -e events.fits -s sc.fits -o ltcube.fits -r 6 -t 40 -z 90 -n 8
```

### Specify a time range directly

Omit `evfile` and supply both `tmin` and `tmax` in Fermi Mission Elapsed Time (MET) seconds. This example uses one continuous 86,400-second interval without applying GTIs from an event file.

```sh
gtltcubers scfile=sc.fits tmin=472098694 tmax=472185094 outfile=day.fits
```

### Use multiple files

Both `evfile` and `scfile` accept a list such as `scfile=@spacecraft.txt`. Put one path per line. Relative paths start from the working directory. The program merges overlapping GTIs and processes spacecraft files in list order. Avoid overlapping FT2 records because each record contributes separately.

### Options

Run `gtltcubers --help` for the full list. The CLI accepts Fermitools-style `name=value` arguments and standard long options such as `--zmax 90`. It reads parameters directly without a PFILES setup.

| Parameter | Default | Effect |
|---|---|---|
| `evfile` (`-e`) | — | Read GTIs from an FT1 or GTI file. Omit for an explicit MET range. |
| `scfile` (`-s`) | Required | Read pointing and livetime from an FT2 file. |
| `outfile` (`-o`) | `expCube.fits` | Set the output FITS path. |
| `evtable`, `sctable` | `EVENTS`, `SC_DATA` | Select the extension containing the DSS time reference and the spacecraft table. |
| `binsz` or `order` (`-r`) | 1° | Choose a target pixel size or set HEALPix order directly (0–9). NSIDE = 2^order, up to 512. |
| `dcostheta` or `thetabins` (`-t`) | 0.025 | Set the number of bins to floor(1/dcostheta) or specify the count directly. |
| `phibins` (`-p`) | 0 | Set the number of azimuth bins folded into 0–45°. Positive values require `RA_SCX` and `DEC_SCX`. |
| `zmin`, `zmax` (`-z`) | 0°, 180° | Set the lower and upper zenith-angle limits. |
| `nthreads` (`-n`) | 1 | Request worker threads, capped at the available logical CPU count. |
| `chatter` | 2 | Show progress and ETA in a terminal. Use 1 for warnings only or 0 for quiet operation. |
| `clobber` | `yes` | Set to `no` to refuse to replace an existing file. |

Choose only one of `binsz` and `order`, and only one of `dcostheta` and `thetabins`.

## Download a binary

On the repository’s **Releases** page, download the `.tar.gz` archive and the matching `.tar.gz.sha256` file for your platform.

| System | x86_64 | ARM64 |
|---|---|---|
| Linux | `gtltcubers-linux-x86_64` | `gtltcubers-linux-arm64` |
| macOS | `gtltcubers-macos-x86_64` | `gtltcubers-macos-arm64` |

Run these commands in the download directory. Replace the Apple Silicon package name with the one for your platform. The PATH change lasts for the current shell session.

```sh
pkg=gtltcubers-macos-arm64
shasum -a 256 -c "$pkg.tar.gz.sha256"
tar -xzf "$pkg.tar.gz"
export PATH="$PWD/$pkg:$PATH"
gtltcubers --help
```

## Build from source

Use stable Rust with support for the 2024 edition, Cargo, a C compiler, and make. Cargo builds CFITSIO from bundled source. From the repository root, run

```sh
cargo build --release --locked
./target/release/gtltcubers --version
```

Use `./target/release/gtltcubers` in place of `gtltcubers` in the examples above.

## FITS output

For each spacecraft record, let *T* be its duration, *G* the duration inside the GTIs, and *L* the recorded `LIVETIME`. The output contains four binary tables.

| Extension | Contents |
|---|---|
| `EXPOSURE` | Livetime in seconds. Each accepted record contributes L × G/T. |
| `WEIGHTED_EXPOSURE` | Livetime weighted by the live fraction. Each contribution is L × G/T × L/T. |
| `CTHETABOUNDS` | Cosine bounds for the incidence-angle bins. |
| `GTI` | Merged good time intervals with double-precision start and stop times. |

Each exposure table has one row per NESTED HEALPix pixel. For *N* incidence-angle bins, edge *i* is 1 − (i/N)², from 1 down to 0. Only directions with cos θ > 0 contribute. The first *N* elements of `COSBINS` integrate over all azimuths. Each optional azimuth bin adds another block of *N* elements. Adding those blocks to the first block would double-count livetime.

Workers share the spacecraft records and process separate pixel tiles. Each tile accumulates both exposure tables in `f64` and rounds once to `f32` for the FITS columns. Temporary storage is 16 × pixels per tile × thetabins × (1 + phibins) bytes per active task, or 160 KiB for a default 256-pixel tile.

## Tests and validation

Run the self-contained tests from the repository root.

```sh
cargo test --release --locked
```

The optional 3C279 comparison requires three files outside the repository in `../tests/` — `sc.fits`, `3C279_gti.fits`, and `3C279_ltcube.fits`. With those files in place, run

```sh
cargo test --release --locked -- --include-ignored --nocapture
```

For the 3C279 sample with `zmax=90` and `phibins=0`, all 49,152 pixel coordinates and all 40 pairs of bin boundaries matched the reference exactly. Normalized absolute error is the sum of absolute differences divided by the sum of reference livetimes.

| Extension | Mean absolute difference (s) | Maximum absolute difference (s) | Normalized absolute error |
|---|---:|---:|---:|
| EXPOSURE | 0.04836 | 0.96875 | 4.45 × 10⁻⁷ |
| WEIGHTED_EXPOSURE | 0.04291 | 0.953125 | 4.34 × 10⁻⁷ |

The reference cube was combined with `gtltsum`, so the summation order can affect rounding. The final input GTI ends about 0.000173 seconds later than the reference. Separate synthetic tests cover azimuth binning and small contributions to large totals.

## Releases

Pushing a tag beginning with `v` triggers builds for all four platforms. After the builds, tests, and checksum checks pass, GitHub Actions creates a Release with generated notes, archives, and checksums. Pushes to `main` and manual runs produce downloadable Actions artifacts only.

## Fermitools references

- [gtltcube entry point](https://github.com/fermi-lat/Likelihood/blob/master/src/makeExposureCube/makeExposureCube.cxx) and [default parameters](https://github.com/fermi-lat/Likelihood/blob/master/pfiles/gtltcube.par)
- [GTI overlap and livetime weighting](https://github.com/fermi-lat/Likelihood/blob/master/src/LikeExposure.cxx)
- [HEALPix resolution and zenith cuts](https://github.com/fermi-lat/map_tools/blob/master/src/Exposure.cxx)
- [Incidence and azimuth binning](https://github.com/fermi-lat/healpix/blob/master/src/CosineBinner.cxx)

## License

The original `gtltcubers` code is available under the [MIT License](LICENSE). See [Third-party notices](THIRD_PARTY_NOTICES) for the Fermi-LAT copyright notice and BSD 3-Clause license terms.
