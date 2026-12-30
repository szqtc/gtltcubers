use fitsio::{
    FitsFile,
    tables::{ColumnDataType, ColumnDescription},
};
use gtltcubers::{Config, ltcube_main, order_for_binsz};
use std::path::Path;

fn table(path: &Path, ext: &str, cols: &[(&str, &[f64])]) {
    let mut f = FitsFile::create(path).open().unwrap();
    let desc: Vec<_> = cols
        .iter()
        .map(|(name, _)| {
            ColumnDescription::new(*name)
                .with_type(ColumnDataType::Double)
                .create()
                .unwrap()
        })
        .collect();
    let h = f.create_table(ext, &desc).unwrap();
    for &(name, values) in cols {
        h.write_col(&mut f, name, values).unwrap();
    }
}
fn read(f: &mut FitsFile, ext: &str, col: &str) -> Vec<f32> {
    f.hdu(ext).unwrap().read_col(f, col).unwrap()
}
#[test]
fn pixel_resolution() {
    assert_eq!(order_for_binsz(1.).unwrap(), 6);
    assert_eq!(order_for_binsz(0.5).unwrap(), 7);
    assert_eq!(order_for_binsz(0.001).unwrap(), 9);
    assert!(order_for_binsz(0.).is_err());
}

#[test]
fn partial_intervals_phi_and_threads() {
    let temp = tempfile::tempdir().unwrap();
    let sc = temp.path().join("sc.fits");
    let ev = temp.path().join("ev.fits");
    let out = temp.path().join("out.fits");
    table(
        &sc,
        "SC_DATA",
        &[
            ("START", &[0.]),
            ("STOP", &[10.]),
            ("LIVETIME", &[8.]),
            ("RA_SCZ", &[0.]),
            ("DEC_SCZ", &[90.]),
            ("RA_SCX", &[10.]),
            ("DEC_SCX", &[0.]),
            ("RA_ZENITH", &[0.]),
            ("DEC_ZENITH", &[90.]),
        ],
    );
    // Two disjoint intervals within one row, plus an overlapping selection.
    table(
        &ev,
        "GTI",
        &[("START", &[6., 1., 2.]), ("STOP", &[8., 3., 4.])],
    );
    let mut c = Config {
        order: 0,
        thetabins: 4,
        phibins: 2,
        zmax: 60.,
        ..Config::default()
    };
    let run = |c: &Config, event: &str| {
        ltcube_main(sc.to_str().unwrap(), event, out.to_str().unwrap(), c).unwrap();
        let mut f = FitsFile::open(&out).unwrap();
        [
            read(&mut f, "EXPOSURE", "COSBINS"),
            read(&mut f, "WEIGHTED_EXPOSURE", "COSBINS"),
        ]
    };
    let ev = ev.to_str().unwrap();
    let data = run(&c, ev);
    // NSIDE=1 north cap: cos(theta)=2/3, phi=35 degrees after folding.
    for (cube, v) in data.iter().zip([4., 3.2]) {
        let mut expected = vec![0f32; 144];
        for i in 0..4 {
            expected[i * 12 + 2] = v;
            expected[i * 12 + 10] = v;
        }
        assert_eq!(cube, &expected);
    }
    c.nthreads = 5;
    assert_eq!(run(&c, ev), data);
    c.time = Some((2., 7.));
    assert_eq!(run(&c, ""), data);
    c.zmin = 50.;
    assert!(run(&c, "")[0].iter().all(|&v| v == 0.));
    assert!(ltcube_main(sc.to_str().unwrap(), ev, out.to_str().unwrap(), &c).is_err());
    c.time = None;
    c.clobber = false;
    assert!(ltcube_main(sc.to_str().unwrap(), ev, out.to_str().unwrap(), &c).is_err());
}

#[test]
fn zenith_nadir_boundaries_and_extver() {
    let temp = tempfile::tempdir().unwrap();
    let sc_zen = temp.path().join("sc_zen.fits");
    let sc_nadir = temp.path().join("sc_nadir.fits");
    let out = temp.path().join("out.fits");
    // Order 0 has equator pixels at (RA=0, DEC=0) and (RA=180, DEC=0).
    table(
        &sc_zen,
        "SC_DATA",
        &[
            ("START", &[0.]),
            ("STOP", &[10.]),
            ("LIVETIME", &[10.]),
            ("RA_SCZ", &[0.]),
            ("DEC_SCZ", &[0.]),
            ("RA_ZENITH", &[0.]),
            ("DEC_ZENITH", &[0.]),
        ],
    );
    table(
        &sc_nadir,
        "SC_DATA",
        &[
            ("START", &[0.]),
            ("STOP", &[10.]),
            ("LIVETIME", &[10.]),
            ("RA_SCZ", &[180.]),
            ("DEC_SCZ", &[0.]),
            ("RA_ZENITH", &[0.]),
            ("DEC_ZENITH", &[0.]),
        ],
    );
    let mut c = Config {
        order: 0,
        thetabins: 4,
        zmin: 0.,
        zmax: 90.,
        time: Some((0., 10.)),
        chatter: 0,
        ..Config::default()
    };
    ltcube_main(sc_zen.to_str().unwrap(), "", out.to_str().unwrap(), &c).unwrap();
    let mut f = FitsFile::open(&out).unwrap();
    let ra = read(&mut f, "EXPOSURE", "RA");
    let dec = read(&mut f, "EXPOSURE", "DEC");
    let bins = read(&mut f, "EXPOSURE", "COSBINS");
    let pix0 = ra
        .iter()
        .zip(&dec)
        .position(|(&r, &d)| r == 0. && d == 0.)
        .unwrap();
    assert_eq!(bins[pix0 * 4], 10.);
    for ext in ["EXPOSURE", "WEIGHTED_EXPOSURE", "CTHETABOUNDS", "GTI"] {
        assert_eq!(
            f.hdu(ext)
                .unwrap()
                .read_key::<i64>(&mut f, "EXTVER")
                .unwrap(),
            1
        );
    }

    c.zmin = 10.;
    c.zmax = 180.;
    ltcube_main(sc_nadir.to_str().unwrap(), "", out.to_str().unwrap(), &c).unwrap();
    let mut f = FitsFile::open(&out).unwrap();
    let bins = read(&mut f, "EXPOSURE", "COSBINS");
    let pix180 = ra
        .iter()
        .zip(&dec)
        .position(|(&r, &d)| r == 180. && d == 0.)
        .unwrap();
    assert_eq!(bins[pix180 * 4], 10.);
}

#[test]
fn nonfinite_zenith_requires_an_active_cut_to_fail() {
    let temp = tempfile::tempdir().unwrap();
    let sc = temp.path().join("sc.fits");
    let out = temp.path().join("out.fits");
    table(
        &sc,
        "SC_DATA",
        &[
            ("START", &[0.]),
            ("STOP", &[10.]),
            ("LIVETIME", &[8.]),
            ("RA_SCZ", &[0.]),
            ("DEC_SCZ", &[0.]),
            ("RA_ZENITH", &[f64::NAN]),
            ("DEC_ZENITH", &[0.]),
        ],
    );
    let run = |zmin, zmax| {
        let c = Config {
            order: 0,
            thetabins: 4,
            zmin,
            zmax,
            time: Some((0., 10.)),
            chatter: 0,
            ..Config::default()
        };
        ltcube_main(sc.to_str().unwrap(), "", out.to_str().unwrap(), &c)
    };
    run(0., 180.).unwrap();
    let mut f = FitsFile::open(&out).unwrap();
    // At order 0, pixel 4 points along SCZ (RA = Dec = 0).
    assert_eq!(read(&mut f, "EXPOSURE", "COSBINS")[4 * 4], 8.);
    assert_eq!(read(&mut f, "WEIGHTED_EXPOSURE", "COSBINS")[4 * 4], 6.4);
    for (min, max) in [(0., 90.), (10., 180.), (10., 90.)] {
        let err = run(min, max).unwrap_err();
        assert!(err.to_string().contains("invalid SC pointing"));
    }
}

#[test]
fn rejects_nonfinite_pointing_and_invalid_output_paths() {
    let temp = tempfile::tempdir().unwrap();
    let sc_nan = temp.path().join("sc_nan.fits");
    let sc_nan_unused = temp.path().join("sc_nan_unused.fits");
    let out = temp.path().join("out.fits");
    table(
        &sc_nan,
        "SC_DATA",
        &[
            ("START", &[0.]),
            ("STOP", &[10.]),
            ("LIVETIME", &[10.]),
            ("RA_SCZ", &[f64::NAN]),
            ("DEC_SCZ", &[0.]),
            ("RA_ZENITH", &[f64::NAN]),
            ("DEC_ZENITH", &[0.]),
        ],
    );
    table(
        &sc_nan_unused,
        "SC_DATA",
        &[
            ("START", &[0., 10.]),
            ("STOP", &[10., 20.]),
            ("LIVETIME", &[0., 10.]),
            ("RA_SCZ", &[f64::NAN, 0.]),
            ("DEC_SCZ", &[0., 0.]),
            ("RA_ZENITH", &[f64::NAN, 0.]),
            ("DEC_ZENITH", &[0., 0.]),
        ],
    );
    let c = Config {
        order: 0,
        thetabins: 4,
        zmax: 90.,
        time: Some((0., 20.)),
        chatter: 0,
        ..Config::default()
    };
    assert!(ltcube_main(sc_nan.to_str().unwrap(), "", out.to_str().unwrap(), &c).is_err());
    ltcube_main(
        sc_nan_unused.to_str().unwrap(),
        "",
        out.to_str().unwrap(),
        &c,
    )
    .unwrap();

    // Upfront output path validation rejects invalid targets before reading inputs.
    let missing_sc = temp.path().join("does_not_exist.fits");
    for (bad_out, expected_err) in [
        ("".to_owned(), "missing output filename"),
        (temp.path().to_str().unwrap().to_owned(), "directory"),
        (
            format!("{}/", temp.path().join("cube.fits").display()),
            "missing output filename",
        ),
        (
            temp.path()
                .join("missing_dir")
                .join("cube.fits")
                .to_str()
                .unwrap()
                .to_owned(),
            "No such file",
        ),
    ] {
        let err = ltcube_main(missing_sc.to_str().unwrap(), "", &bad_out, &c)
            .unwrap_err()
            .to_string();
        assert!(
            err.to_lowercase().contains(&expected_err.to_lowercase()),
            "unexpected error for outfile={bad_out:?}: {err}"
        );
    }

    // CLI integration: option values with '=' are preserved, and evfile+tmin/tmax conflicts fail.
    let bin = env!("CARGO_BIN_EXE_gtltcubers");
    let eq_out = temp.path().join("a=b.fits");
    let status = std::process::Command::new(bin)
        .args([
            "-s",
            sc_nan_unused.to_str().unwrap(),
            "--tmin",
            "0",
            "--tmax",
            "20",
            "-o",
            "a=b.fits",
            "-r",
            "0",
            "-t",
            "4",
            "--chatter",
            "0",
        ])
        .current_dir(temp.path())
        .status()
        .unwrap();
    assert!(status.success());
    assert!(eq_out.exists());
    assert!(!temp.path().join("--a=b.fits").exists());

    let ev = temp.path().join("ev.fits");
    table(&ev, "GTI", &[("START", &[0.]), ("STOP", &[20.])]);
    let conflict = std::process::Command::new(bin)
        .args([
            format!("scfile={}", sc_nan_unused.display()),
            format!("evfile={}", ev.display()),
            "tmin=0".into(),
            "tmax=20".into(),
            format!("outfile={}", out.display()),
        ])
        .output()
        .unwrap();
    assert!(!conflict.status.success());
    let partial_time = std::process::Command::new(bin)
        .args([
            format!("scfile={}", sc_nan_unused.display()),
            "tmin=0".into(),
            format!("outfile={}", out.display()),
        ])
        .output()
        .unwrap();
    assert!(!partial_time.status.success());
}

#[test]
#[ignore = "full 3C279 comparison requires ../tests/*.fits and a release build"]
fn reference_3c279() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("cube.fits");
    let c = Config {
        zmax: 90.,
        nthreads: 8,
        ..Config::default()
    };
    ltcube_main(
        "../tests/sc.fits",
        "../tests/3C279_gti.fits",
        out.to_str().unwrap(),
        &c,
    )
    .unwrap();
    let mut f = FitsFile::open(out).unwrap();
    let mut reference = FitsFile::open("../tests/3C279_ltcube.fits").unwrap();
    for ext in ["EXPOSURE", "WEIGHTED_EXPOSURE"] {
        for col in ["RA", "DEC"] {
            assert_eq!(read(&mut f, ext, col), read(&mut reference, ext, col));
        }
        let x = read(&mut f, ext, "COSBINS");
        let y = read(&mut reference, ext, "COSBINS");
        assert_eq!(x.len(), y.len());
        let mut max = 0f64;
        let mut sum = 0.;
        let mut total = 0.;
        for (a, b) in x.iter().zip(&y) {
            let d = (*a as f64 - *b as f64).abs();
            max = max.max(d);
            sum += d;
            total += *b as f64;
        }
        println!(
            "{ext}: max={max} s, mean={} s, normalized absolute error={}",
            sum / x.len() as f64,
            sum / total
        );
        assert!(sum / total < 6e-7 && max < 1.5);
    }
    for col in ["CTHETA_MIN", "CTHETA_MAX"] {
        assert_eq!(
            read(&mut f, "CTHETABOUNDS", col),
            read(&mut reference, "CTHETABOUNDS", col)
        );
    }
    let mut input = FitsFile::open("../tests/3C279_gti.fits").unwrap();
    for col in ["START", "STOP"] {
        let times = |f: &mut FitsFile| f.hdu("GTI").unwrap().read_col::<f64>(f, col).unwrap();
        assert_eq!(times(&mut f), times(&mut input));
    }
    let h = f.hdu("EXPOSURE").unwrap();
    assert_eq!(
        h.read_key::<String>(&mut f, "DATE-OBS").unwrap(),
        "2015-12-18T02:31:30.000000"
    );
}

#[test]
fn small_contributions_survive_large_totals() {
    // At 10^7 seconds each 0.25 s addition would disappear from an f32 sum.
    let temp = tempfile::tempdir().unwrap();
    let sc = temp.path().join("sc.fits");
    let out = temp.path().join("out.fits");
    let first = 10_000_000.;
    let mut starts = vec![0.];
    starts.extend((0..16).map(|i| first + i as f64));
    let mut stops = starts[1..].to_vec();
    stops.push(first + 16.);
    let mut live = vec![0.25; starts.len()];
    live[0] = first;
    let zero = vec![0.; starts.len()];
    let north = vec![90.; starts.len()];
    table(
        &sc,
        "SC_DATA",
        &[
            ("START", &starts),
            ("STOP", &stops),
            ("LIVETIME", &live),
            ("RA_SCZ", &zero),
            ("DEC_SCZ", &north),
            ("RA_SCX", &zero),
            ("DEC_SCX", &zero),
            ("RA_ZENITH", &zero),
            ("DEC_ZENITH", &north),
        ],
    );
    let mut config = Config {
        order: 3,
        thetabins: 4,
        phibins: 3,
        time: Some((0., first + 16.)),
        ..Config::default()
    };
    for threads in [1, 5] {
        config.nthreads = threads;
        ltcube_main(sc.to_str().unwrap(), "", out.to_str().unwrap(), &config).unwrap();
        let mut f = FitsFile::open(&out).unwrap();
        for (ext, expected) in [
            ("EXPOSURE", 10_000_004.),
            ("WEIGHTED_EXPOSURE", 10_000_001.),
        ] {
            let dec = read(&mut f, ext, "DEC");
            let bins = read(&mut f, ext, "COSBINS");
            let (pixels, tail) = bins.as_chunks::<16>();
            assert!(tail.is_empty());
            assert_eq!(pixels.len(), dec.len());
            for (d, pixel) in dec.iter().zip(pixels) {
                if *d == 0. {
                    continue;
                }
                let value = if *d > 0. { expected } else { 0. };
                assert_eq!(pixel[..4].iter().sum::<f32>(), value);
                assert_eq!(pixel[4..].iter().sum::<f32>(), value);
            }
        }
    }
}
