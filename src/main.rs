use gtltcubers::{Config, ltcube_main, order_for_binsz};
use std::error::Error;

fn run() -> Result<(), Box<dyn Error>> {
    let mut o = getopts::Options::new();
    for (s, l, desc) in [
        ("e", "evfile", "FT1 or GTI file (omit for tmin/tmax)"),
        ("s", "scfile", "FT2 spacecraft file"),
        ("o", "outfile", "Output [expCube.fits]"),
        (
            "",
            "evtable",
            "FT1 extension for DSS GTI reference [EVENTS]",
        ),
        ("", "file_version", "Output VERSION [1]"),
        ("", "chatter", "Verbosity [2]"),
        ("", "sctable", "FT2 extension [SC_DATA]"),
        ("", "binsz", "Target pixel size in degrees [1]"),
        ("r", "order", "HEALPix order instead of binsz [6]"),
        ("", "dcostheta", "Cosine step parameter [0.025]"),
        ("t", "thetabins", "Number of bins instead of dcostheta [40]"),
        ("p", "phibins", "Folded azimuth bins [0]"),
        ("", "zmin", "Minimum zenith angle [0]"),
        ("z", "zmax", "Maximum zenith angle [180]"),
        ("n", "nthreads", "Worker threads [1]"),
        ("", "tmin", "Start MET without evfile"),
        ("", "tmax", "Stop MET without evfile"),
        ("", "clobber", "Replace existing file [yes]"),
    ] {
        o.optopt(s, l, desc, "VALUE");
    }
    o.optflag("h", "help", "Print help");
    o.optflag("V", "version", "Print version");
    let args: Vec<_> = std::env::args()
        .skip(1)
        .map(|a| {
            if !a.starts_with('-') && a.contains('=') {
                format!("--{a}")
            } else {
                a
            }
        })
        .collect();
    let m = o.parse(&args)?;
    if args.is_empty() || m.opt_present("help") {
        print!(
            "{}",
            o.usage("gtltcubers scfile=FT2 evfile=FT1 outfile=cube.fits [options]")
        );
        return Ok(());
    }
    if m.opt_present("version") {
        println!("{}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if !m.free.is_empty() {
        return Err(format!("unexpected arguments: {:?}", m.free).into());
    }
    let mut c = Config::default();
    if m.opt_present("order") && m.opt_present("binsz") {
        return Err("choose order or binsz".into());
    }
    if m.opt_present("thetabins") && m.opt_present("dcostheta") {
        return Err("choose thetabins or dcostheta".into());
    }
    c.order = m.opt_get_default("order", order_for_binsz(m.opt_get_default("binsz", 1.)?)?)?;
    let step = m.opt_get_default("dcostheta", 0.025f64)?;
    if !(step > 0. && step <= 1.) {
        return Err("require 0 < dcostheta <= 1".into());
    }
    c.thetabins = m.opt_get_default("thetabins", (1. / step) as usize)?;
    c.phibins = m.opt_get_default("phibins", 0)?;
    c.zmin = m.opt_get_default("zmin", 0.)?;
    c.zmax = m.opt_get_default("zmax", 180.)?;
    c.nthreads = m.opt_get_default("nthreads", 1)?;
    c.sctable = m.opt_str("sctable").unwrap_or(c.sctable);
    c.evtable = m.opt_str("evtable").unwrap_or(c.evtable);
    c.file_version = m.opt_str("file_version").unwrap_or(c.file_version);
    c.chatter = m.opt_get_default("chatter", 2)?;
    c.clobber = match m
        .opt_str("clobber")
        .unwrap_or("yes".into())
        .to_lowercase()
        .as_str()
    {
        "yes" | "true" | "1" => true,
        "no" | "false" | "0" => false,
        _ => return Err("clobber must be yes or no".into()),
    };
    c.time = m.opt_get("tmin")?.zip(m.opt_get("tmax")?);
    ltcube_main(
        &m.opt_str("scfile").ok_or("missing scfile")?,
        &m.opt_str("evfile").unwrap_or_default(),
        &m.opt_str("outfile").unwrap_or("expCube.fits".into()),
        &c,
    )
}
fn main() {
    if let Err(e) = run() {
        eprintln!("gtltcubers: {e}");
        std::process::exit(1)
    }
}
