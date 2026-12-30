//! Fermi LAT livetime cubes, indexed by NESTED pixel, phi block, theta bin.
use fitsio::FitsFile;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::{path::Path, thread};
mod output;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Interval = (f64, f64);

#[derive(Clone, Debug)]
pub struct Config {
    pub order: u8,
    pub thetabins: usize,
    pub phibins: usize,
    pub zmin: f64,
    pub zmax: f64,
    pub nthreads: usize,
    pub time: Option<Interval>,
    pub sctable: String,
    pub evtable: String,
    pub file_version: String,
    pub chatter: u8,
    pub clobber: bool,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            order: 6,
            thetabins: 40,
            phibins: 0,
            zmin: 0.,
            zmax: 180.,
            nthreads: 1,
            time: None,
            sctable: "SC_DATA".into(),
            evtable: "EVENTS".into(),
            file_version: "1".into(),
            chatter: 2,
            clobber: true,
        }
    }
}

pub fn order_for_binsz(degrees: f64) -> Result<u8> {
    if !degrees.is_finite() || degrees <= 0. {
        return Err("binsz must be positive".into());
    }
    let mut order = 0;
    while order < 9 && ((12u32 << (2 * order)) as f64) < 41252. / degrees.powi(2) {
        order += 1
    }
    Ok(order)
}

#[derive(Clone, Copy, Default)]
struct Dir(f64, f64, f64);
impl Dir {
    // Keep the same arithmetic order as astro::SkyDir near horizon cuts.
    fn from_degrees(ra: f64, dec: f64) -> Self {
        Self::new(ra * PI / 180., dec * PI / 180.)
    }
    fn new(ra: f64, dec: f64) -> Self {
        let (s, c) = ra.sin_cos();
        let (z, r) = dec.sin_cos();
        Self(r * c, r * s, z)
    }
    fn dot(self, b: Self) -> f64 {
        self.0 * b.0 + self.1 * b.1 + self.2 * b.2
    }
    fn is_finite(self) -> bool {
        self.0.is_finite() && self.1.is_finite() && self.2.is_finite()
    }
    fn cross(self, b: Self) -> Self {
        Self(
            self.1 * b.2 - self.2 * b.1,
            self.2 * b.0 - self.0 * b.2,
            self.0 * b.1 - self.1 * b.0,
        )
    }
}

fn input_files(spec: &str) -> Result<Vec<String>> {
    let Some(list) = spec.strip_prefix('@') else {
        return Ok(vec![spec.to_owned()]);
    };
    let files: Vec<_> = std::fs::read_to_string(list)?
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty() && !s.starts_with('#'))
        .map(str::to_owned)
        .collect();
    if files.is_empty() {
        return Err(format!("empty file list: {list}").into());
    }
    Ok(files)
}

struct GoodTimeIntervals(Vec<Interval>);
impl GoodTimeIntervals {
    fn read_files(files: &[String], c: &Config) -> Result<Self> {
        let mut rows = Vec::new();
        if files.is_empty() {
            rows.push(c.time.ok_or("provide evfile or both tmin and tmax")?);
        }
        for file in files {
            let mut f = FitsFile::open(file)?;
            // Standalone GTI tables need no EVENTS extension. Follow a local
            // DSS time reference when an FT1 names a different extension.
            let mut extension = "GTI".to_owned();
            if let Ok(events) = f.hdu(c.evtable.as_str()) {
                let count = events.read_key::<i32>(&mut f, "NDSKEYS").unwrap_or(0);
                for i in 1..=count {
                    let kind = events.read_key::<String>(&mut f, &format!("DSTYP{i}"))?;
                    if kind.eq_ignore_ascii_case("TIME")
                        && let Ok(name) = events.read_key::<String>(&mut f, &format!("DSREF{i}"))
                    {
                        extension = name
                            .strip_prefix(':')
                            .ok_or("external DSS time reference is unsupported")?
                            .into();
                    }
                }
            }
            let h = f.hdu(extension.as_str())?;
            let starts = h.read_col::<f64>(&mut f, "START")?;
            let stops = h.read_col::<f64>(&mut f, "STOP")?;
            rows.extend(starts.into_iter().zip(stops));
        }
        if rows.is_empty()
            || rows
                .iter()
                .any(|&(a, b)| !a.is_finite() || !b.is_finite() || a >= b)
        {
            return Err("empty or invalid GTI".into());
        }
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut merged: Vec<Interval> = Vec::new();
        for (a, b) in rows {
            if let Some(last) = merged.last_mut()
                && a <= last.1
            {
                last.1 = last.1.max(b)
            } else {
                merged.push((a, b))
            }
        }
        Ok(Self(merged))
    }
    fn overlap(&self, start: f64, stop: f64, cursor: &mut usize) -> f64 {
        // FT2 rows normally arrive in order. Reposition for out-of-order input.
        if *cursor > 0 && self.0[*cursor - 1].1 > start {
            *cursor = self.0.partition_point(|&(_, b)| b <= start);
        }
        while *cursor < self.0.len() && self.0[*cursor].1 <= start {
            *cursor += 1;
        }
        self.0[*cursor..]
            .iter()
            .take_while(|&&(a, _)| a < stop)
            .map(|&(a, b)| stop.min(b) - start.max(a))
            .sum()
    }
}

struct Spacecraft {
    z: Dir,
    zen: Dir,
    x: Dir,
    y: Dir,
    live: f64,
    weighted: f64,
}
impl Spacecraft {
    fn read_file(file: &str, c: &Config, gti: &GoodTimeIntervals) -> Result<Vec<Self>> {
        let mut f = FitsFile::open(file)?;
        let h = f.hdu(c.sctable.as_str())?;
        let mut col = |name: &str| h.read_col::<f64>(&mut f, name);
        let start = col("START")?;
        let stop = col("STOP")?;
        let live = col("LIVETIME")?;
        let mut dirs = |axis: &str| -> Result<Vec<Dir>> {
            let ra = col(&format!("RA_{axis}"))?;
            let dec = col(&format!("DEC_{axis}"))?;
            Ok(ra
                .into_iter()
                .zip(dec)
                .map(|(a, b)| Dir::from_degrees(a, b))
                .collect())
        };
        let z = dirs("SCZ")?;
        let use_zenith = c.zmin > 0. || c.zmax < 180.;
        let zen = dirs("ZENITH")?;
        let x = if c.phibins > 0 {
            Some(dirs("SCX")?)
        } else {
            None
        };
        let mut rows = Vec::new();
        let mut cursor = 0;
        for i in 0..start.len() {
            let (a, b, l) = (start[i], stop[i], live[i]);
            if !a.is_finite() || !b.is_finite() || b < a || !l.is_finite() || l < 0. {
                return Err(format!("invalid SC time at row {}", i + 1).into());
            }
            if l == 0. || a == b {
                continue;
            }
            let dt = gti.overlap(a, b, &mut cursor);
            if dt == 0. {
                continue;
            }
            let x = x.as_ref().map_or(Dir::default(), |v| v[i]);
            if !z[i].is_finite()
                || (use_zenith && !zen[i].is_finite())
                || (c.phibins > 0 && !x.is_finite())
            {
                return Err(format!("invalid SC pointing at row {}", i + 1).into());
            }
            let y = z[i].cross(x);
            let live = l * (dt / (b - a));
            rows.push(Self {
                z: z[i],
                zen: zen[i],
                x,
                y,
                live,
                weighted: live * (l / (b - a)),
            });
        }
        Ok(rows)
    }
}

struct HealpixCoordinates {
    ra: Vec<f32>,
    dec: Vec<f32>,
    dirs: Vec<Dir>,
}
impl HealpixCoordinates {
    fn init_with_order(order: u8) -> Self {
        let grid = cdshealpix::nested::get(order);
        let mut ra = vec![];
        let mut dec = vec![];
        let dirs = (0..12u64 << (2 * order))
            .map(|i| {
                let (a, b) = grid.center(i);
                ra.push(a.to_degrees() as f32);
                dec.push(b.to_degrees() as f32);
                Dir::from_degrees(a * 180. / PI, b * 180. / PI)
            })
            .collect();
        Self { ra, dec, dirs }
    }
}

// Both values are always updated together. Keep them adjacent in the tile.
#[derive(Default, Clone, Copy)]
struct Exposure {
    live: f64,
    weighted: f64,
}
impl Exposure {
    fn add(&mut self, row: &Spacecraft) {
        self.live += row.live;
        self.weighted += row.weighted;
    }
}

fn phi_edges(bins: usize) -> Vec<f64> {
    (1..bins)
        .map(|i| (std::f64::consts::FRAC_PI_4 * i as f64 / bins as f64).tan())
        .collect()
}

// Fold instrument azimuth into [0, pi/4]. Compare slopes without a division.
// Close to a boundary use the original atan2 expression to retain its rounding.
fn phi_bin(x: f64, y: f64, edges: &[f64]) -> usize {
    let (lo, hi) = (x.min(y), x.max(y));
    if hi == 0. {
        return 0;
    }
    let mut near = false;
    let bin = edges.partition_point(|&t| {
        let v = hi * t;
        near |= (lo - v).abs() <= 8. * f64::EPSILON * hi;
        lo >= v
    });
    if near {
        let f = lo.atan2(hi) / std::f64::consts::FRAC_PI_4;
        return ((f * (edges.len() + 1) as f64) as usize).min(edges.len());
    }
    bin
}

// A NESTED block is spatially compact. For any unit axis u,
// |p.u - center.u| <= |p - center|, so rejected tiles need no pixel scan.
fn tile_bounds(dirs: &[Dir]) -> (Dir, f64) {
    let sum = dirs
        .iter()
        .fold(Dir::default(), |a, b| Dir(a.0 + b.0, a.1 + b.1, a.2 + b.2));
    let scale = 1. / dirs.len() as f64;
    let center = Dir(sum.0 * scale, sum.1 * scale, sum.2 * scale);
    let radius = dirs
        .iter()
        .map(|p| {
            let d = Dir(p.0 - center.0, p.1 - center.1, p.2 - center.2);
            d.dot(d)
        })
        .fold(0., f64::max)
        .sqrt()
        + 1e-13;
    (center, radius)
}

fn ltcube_worker(
    c: &Config,
    rows: &[Spacecraft],
    dirs: &[Dir],
    sums: &mut [Exposure],
    edges: &[f64],
    progress: &ProgressBar,
) {
    let low = if c.zmax < 180. {
        c.zmax.to_radians().cos()
    } else {
        f64::NEG_INFINITY
    };
    let high = if c.zmin > 0. {
        c.zmin.to_radians().cos()
    } else {
        f64::INFINITY
    };
    let cut = low.is_finite() || high.is_finite();
    let n = c.thetabins;
    let stride = n * (1 + c.phibins);
    let (center, radius) = tile_bounds(dirs);
    for batch in rows.chunks(4096) {
        for row in batch {
            if center.dot(row.z) < -radius {
                continue;
            }
            let check_zen = if cut {
                let z = center.dot(row.zen);
                if z + radius < low || z - radius > high {
                    continue;
                }
                z - radius <= low || z + radius >= high
            } else {
                false
            };
            for (i, &p) in dirs.iter().enumerate() {
                if check_zen {
                    let zen = p.dot(row.zen);
                    if !(zen > low && zen < high) {
                        continue;
                    }
                }
                let cos = p.dot(row.z);
                if !cos.is_finite() || cos <= 0. {
                    continue;
                }
                let theta = (((1. - cos).max(0.).sqrt() * n as f64) as usize).min(n - 1);
                let k = i * stride + theta;
                sums[k].add(row);
                if c.phibins > 0 {
                    let phi = if edges.is_empty() {
                        0
                    } else {
                        phi_bin(p.dot(row.x).abs(), p.dot(row.y).abs(), edges)
                    };
                    let j = k + (1 + phi) * n;
                    sums[j].add(row);
                }
            }
        }
        progress.inc((batch.len() * dirs.len()) as u64);
    }
}

pub fn ltcube_main(scfile: &str, evfile: &str, outfile: &str, c: &Config) -> Result<()> {
    if c.order > 9
        || c.thetabins == 0
        || c.nthreads == 0
        || !(0. <= c.zmin && c.zmin < c.zmax && c.zmax <= 180.)
    {
        return Err(
            "require order <= 9, positive thetabins/nthreads and 0 <= zmin < zmax <= 180".into(),
        );
    }
    let stride = c
        .phibins
        .checked_add(1)
        .and_then(|v| v.checked_mul(c.thetabins))
        .filter(|&v| v <= i32::MAX as usize / 4)
        .ok_or("too many bins")?;
    let out = Path::new(outfile);
    if outfile.is_empty() || outfile.ends_with(std::path::is_separator) || out.file_name().is_none()
    {
        return Err("missing output filename".into());
    }
    let out_dir = match out.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    let sc_files = input_files(scfile)?;
    let ev_files = if evfile.is_empty() || evfile.eq_ignore_ascii_case("none") {
        vec![]
    } else {
        if c.time.is_some() {
            return Err("choose evfile or tmin/tmax".into());
        }
        input_files(evfile)?
    };
    match std::fs::symlink_metadata(out) {
        Ok(meta) => {
            if meta.is_dir() || out.is_dir() {
                return Err("output path is a directory".into());
            }
            if !c.clobber {
                return Err("output exists (clobber=no)".into());
            }
            if out.exists() {
                let output = out.canonicalize()?;
                for input in sc_files.iter().chain(&ev_files).map(String::as_str).chain(
                    [scfile, evfile]
                        .into_iter()
                        .filter_map(|s| s.strip_prefix('@')),
                ) {
                    if Path::new(input).canonicalize()? == output {
                        return Err("output would overwrite input".into());
                    }
                }
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    // Verify the output directory exists and is writable before heavy work.
    drop(tempfile::NamedTempFile::new_in(out_dir)?);
    let gti = GoodTimeIntervals::read_files(&ev_files, c)?;
    let mut rows = Vec::new();
    for file in sc_files {
        rows.extend(Spacecraft::read_file(&file, c, &gti)?);
    }
    if rows.is_empty() && c.chatter > 0 {
        eprintln!("warning: no positive livetime inside GTIs")
    }
    let sky = HealpixCoordinates::init_with_order(c.order);
    let npix = sky.dirs.len();
    let threads = c
        .nthreads
        .min(thread::available_parallelism()?.get())
        .min(npix);
    // Smaller tiles keep phi histograms local and distribute small maps evenly.
    let chunk = if npix < 16384 || c.phibins > 0 {
        64
    } else {
        256
    };
    let chunk = chunk.min(npix.div_ceil(threads));
    let edges = phi_edges(c.phibins);
    let rows = &rows;
    if c.chatter >= 2 {
        eprintln!(
            "{} GTIs, {} SC intervals, {npix} pixels, {threads} threads",
            gti.0.len(),
            rows.len()
        );
    }
    let size = npix.checked_mul(stride).ok_or("cube size overflow")?;
    let mut exp = vec![0f32; size];
    let mut weighted = vec![0f32; exp.len()];
    let progress = if c.chatter >= 2 {
        ProgressBar::new(npix as u64 * rows.len() as u64).with_style(ProgressStyle::with_template(
            "Livetime [{elapsed_precise}] {bar:40.cyan/blue} {percent:>3}% ETA {eta_precise}",
        )?)
    } else {
        ProgressBar::hidden()
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    pool.install(|| {
        sky.dirs
            .par_chunks(chunk)
            .zip(exp.par_chunks_mut(chunk * stride))
            .zip(weighted.par_chunks_mut(chunk * stride))
            // Rayon reuses scratch within each job. No full-sized f64 map.
            .for_each_init(
                || vec![Exposure::default(); chunk * stride],
                |scratch, ((dirs, e), w)| {
                    let sums = &mut scratch[..e.len()];
                    sums.fill(Exposure::default());
                    ltcube_worker(c, rows, dirs, sums, &edges, &progress);
                    // Round once after all SC files have contributed to this tile.
                    for (sum, (live, weighted)) in sums.iter().zip(e.iter_mut().zip(w)) {
                        *live = sum.live as f32;
                        *weighted = sum.weighted as f32;
                    }
                },
            );
    });
    progress.finish();
    output::write(out, c, &gti, &sky, &exp, &weighted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cursor_handles_gaps_and_out_of_order_rows() {
        let gti = GoodTimeIntervals(vec![(1., 3.), (4., 6.), (7., 9.)]);
        let mut cursor = 0;
        for (a, b, expected) in [
            (0., 1., 0.),
            (2., 8., 4.),
            (6., 7., 0.),
            (9., 10., 0.),
            (1., 5., 3.),
        ] {
            assert_eq!(gti.overlap(a, b, &mut cursor), expected);
        }
    }

    #[test]
    fn folded_lookup_matches_atan2_including_edges() {
        for bins in [1, 2, 3, 8, 19, 64] {
            let edges = phi_edges(bins);
            assert_eq!(phi_bin(0., 0., &edges), 0);
            for i in 0..=bins * 100 {
                let angle = std::f64::consts::FRAC_PI_4 * i as f64 / (bins * 100) as f64;
                for a in [angle, angle.next_down(), angle.next_up()] {
                    let (x, y) = a.sin_cos();
                    let (x, y) = (x.abs(), y.abs());
                    let folded = x.min(y).atan2(x.max(y)) / std::f64::consts::FRAC_PI_4;
                    let expected = ((folded * bins as f64) as usize).min(bins - 1);
                    assert_eq!(phi_bin(x, y, &edges), expected);
                    assert_eq!(phi_bin(y, x, &edges), expected);
                }
            }
        }
    }
}
