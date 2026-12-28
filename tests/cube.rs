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
    c.clobber = false;
    assert!(ltcube_main(sc.to_str().unwrap(), ev, out.to_str().unwrap(), &c).is_err());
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
        assert!(sum / total < 1.1e-6 && max < 3.);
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
