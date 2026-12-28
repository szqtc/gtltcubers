use super::{Config, ltcube_main};
use pyo3::{exceptions::PyRuntimeError, prelude::*};

/// Compute a LAT livetime cube from FT2 and GTI files.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature=(scfile,evfile,outfile,order=6,thetabins=40,phibins=0,zmax=180.,nthreads=1,zmin=0.,clobber=true,chatter=2))]
fn ltcube_phi(
    py: Python<'_>,
    scfile: String,
    evfile: String,
    outfile: String,
    order: u8,
    thetabins: usize,
    phibins: usize,
    zmax: f64,
    nthreads: usize,
    zmin: f64,
    clobber: bool,
    chatter: u8,
) -> PyResult<()> {
    let config = Config {
        order,
        thetabins,
        phibins,
        zmax,
        nthreads,
        zmin,
        clobber,
        chatter,
        ..Config::default()
    };
    py.detach(move || ltcube_main(&scfile, &evfile, &outfile, &config).map_err(|e| e.to_string()))
        .map_err(PyRuntimeError::new_err)
}
#[pymodule]
fn libgtltcubers(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(ltcube_phi, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))
}
