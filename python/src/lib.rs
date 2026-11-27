//! `bio_rs._core` — PyO3 extension exposing every `br-*` crate as a submodule.
use pyo3::prelude::*;

mod pyliftover;
mod dendropy;
mod obonet;

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    pyliftover::register(m)?;
    dendropy::register(m)?;
    obonet::register(m)?;
    Ok(())
}
