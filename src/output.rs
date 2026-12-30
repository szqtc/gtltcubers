use super::*;
use fitsio::{
    hdu::FitsHdu,
    tables::{ColumnDataType as Type, ColumnDescription, ConcreteColumnDescription},
};
use hifitime::{Duration, Epoch};

fn date(met: f64) -> String {
    let t = Epoch::from_gregorian_utc_at_midnight(2001, 1, 1)
        .to_time_scale(hifitime::TimeScale::TAI)
        + Duration::from_seconds(met);
    let (y, m, d, h, min, s, ns) = t.to_gregorian_utc();
    format!(
        "{y:04}-{m:02}-{d:02}T{h:02}:{min:02}:{s:02}.{:06}",
        ns / 1000
    )
}
fn column(name: &str, ty: Type, n: usize) -> Result<ConcreteColumnDescription> {
    Ok(ColumnDescription::new(name)
        .with_type(ty)
        .that_repeats(n)
        .create()?)
}
// fitsio's default floating header format has only nine decimal places.
fn precise(f: &mut FitsFile, key: &str, value: f64) -> Result<()> {
    let key = std::ffi::CString::new(key)?;
    let mut status = 0;
    // SAFETY: the current HDU and key remain live throughout the CFITSIO call.
    unsafe {
        fitsio_sys::ffpkyd(
            f.as_raw(),
            key.as_ptr(),
            value,
            15,
            std::ptr::null(),
            &mut status,
        );
    }
    Ok(fitsio::errors::check_status(status)?)
}
fn common(f: &mut FitsFile, h: &FitsHdu, start: f64, stop: f64) -> Result<()> {
    for (k, v) in [
        ("TELESCOP", "GLAST"),
        ("INSTRUME", "LAT"),
        ("RADECSYS", "FK5"),
        ("TIMESYS", "TT"),
        ("TIMEUNIT", "s"),
        ("TIMEREF", "LOCAL"),
        ("CREATOR", concat!("gtltcubers ", env!("CARGO_PKG_VERSION"))),
    ] {
        h.write_key(f, k, v)?
    }
    h.write_key(f, "EQUINOX", 2000.)?;
    h.write_key(f, "MJDREFI", 51910)?;
    h.write_key(f, "TIMEZERO", 0.)?;
    h.write_key(
        f,
        "DATE",
        chrono::Utc::now().format("%Y-%m-%dT%H:%M:%S").to_string(),
    )?;
    h.write_key(f, "DATE-OBS", date(start))?;
    h.write_key(f, "DATE-END", date(stop))?;
    precise(f, "MJDREFF", 64.184 / 86400.)?;
    precise(f, "TSTART", start)?;
    precise(f, "TSTOP", stop)
}

pub(super) fn write(
    out: &Path,
    c: &Config,
    gti: &GoodTimeIntervals,
    sky: &HealpixCoordinates,
    exp: &[f32],
    weighted: &[f32],
) -> Result<()> {
    let start = gti.0[0].0;
    let stop = gti.0.last().unwrap().1;
    let out_dir = match out.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    let tmp = tempfile::NamedTempFile::new_in(out_dir)?;
    let mut f = FitsFile::create(tmp.path()).overwrite().open()?;
    let h = f.primary_hdu()?;
    h.write_key(&mut f, "VERSION", c.file_version.as_str())?;
    common(&mut f, &h, start, stop)?;
    h.write_key(
        &mut f,
        "FILENAME",
        out.file_name()
            .ok_or("missing output filename")?
            .to_string_lossy()
            .as_ref(),
    )?;
    let n = c.thetabins;
    for (name, data) in [("EXPOSURE", exp), ("WEIGHTED_EXPOSURE", weighted)] {
        let h = f.create_table(
            name,
            &[
                column("COSBINS", Type::Float, n * (1 + c.phibins))?,
                column("RA", Type::Float, 1)?,
                column("DEC", Type::Float, 1)?,
            ],
        )?;
        h.write_col(&mut f, "COSBINS", data)?;
        h.write_col(&mut f, "RA", &sky.ra)?;
        h.write_col(&mut f, "DEC", &sky.dec)?;
        common(&mut f, &h, start, stop)?;
        for (k, v) in [
            ("PIXTYPE", "HEALPIX"),
            ("ORDERING", "NESTED"),
            ("COORDSYS", "EQU"),
            ("THETABIN", "SQRT(1-COSTHETA)"),
            ("TUNIT1", "s"),
            ("TUNIT2", "deg"),
            ("TUNIT3", "deg"),
            ("DSTYP1", "TIME"),
            ("DSUNI1", "s"),
            ("DSVAL1", "TABLE"),
            ("DSREF1", ":GTI"),
        ] {
            h.write_key(&mut f, k, v)?
        }
        for (k, v) in [
            ("NSIDE", 1usize << c.order),
            ("FIRSTPIX", 0),
            ("LASTPIX", sky.ra.len() - 1),
            ("NBRBINS", n),
            ("PHIBINS", c.phibins),
            ("NDSKEYS", 1),
            ("EXTVER", 1),
        ] {
            h.write_key(&mut f, k, v as i64)?
        }
        for (k, v) in [
            ("COSMIN", 0.),
            ("ZENMIN", c.zmin),
            ("ZENMAX", c.zmax),
            ("TLMIN2", 0.),
            ("TLMAX2", 360.),
            ("TLMIN3", -90.),
            ("TLMAX3", 90.),
        ] {
            h.write_key(&mut f, k, v)?
        }
    }
    let h = f.create_table(
        "CTHETABOUNDS",
        &[
            column("CTHETA_MIN", Type::Float, 1)?,
            column("CTHETA_MAX", Type::Float, 1)?,
        ],
    )?;
    let edges: Vec<_> = (0..=n)
        .map(|i| (1. - (i as f64 / n as f64).powi(2)) as f32)
        .collect();
    h.write_col(&mut f, "CTHETA_MIN", &edges[1..])?;
    h.write_col(&mut f, "CTHETA_MAX", &edges[..n])?;
    common(&mut f, &h, start, stop)?;
    h.write_key(&mut f, "HDUCLASS", "OGIP")?;
    h.write_key(&mut f, "EXTVER", 1i64)?;
    let h = f.create_table(
        "GTI",
        &[
            column("START", Type::Double, 1)?,
            column("STOP", Type::Double, 1)?,
        ],
    )?;
    let (starts, stops): (Vec<_>, Vec<_>) = gti.0.iter().copied().unzip();
    h.write_col(&mut f, "START", &starts)?;
    h.write_col(&mut f, "STOP", &stops)?;
    common(&mut f, &h, start, stop)?;
    for (k, v) in [
        ("HDUCLASS", "OGIP"),
        ("HDUCLAS1", "GTI"),
        ("HDUCLAS2", "ALL"),
        ("TUNIT1", "s"),
        ("TUNIT2", "s"),
    ] {
        h.write_key(&mut f, k, v)?
    }
    h.write_key(&mut f, "EXTVER", 1i64)?;
    precise(&mut f, "TELAPSE", stop - start)?;
    precise(&mut f, "ONTIME", gti.0.iter().map(|(a, b)| b - a).sum())?;
    for i in 0..f.num_hdus()? {
        f.hdu(i)?;
        let mut status = 0;
        // SAFETY: f owns a valid, writable CFITSIO handle for the selected HDU.
        unsafe {
            fitsio_sys::ffpcks(f.as_raw(), &mut status);
        }
        fitsio::errors::check_status(status)?;
    }
    drop(f);
    if c.clobber {
        tmp.persist(out)?;
    } else {
        tmp.persist_noclobber(out)?;
    }
    Ok(())
}
