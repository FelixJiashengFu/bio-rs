//! `bio_rs._core` — PyO3 extension exposing every `br-*` crate as a submodule.
use pyo3::prelude::*;

mod pyliftover;
mod dendropy;
mod obonet;
mod seqstat;
mod trees;
mod newick;
mod vcfpy;
mod eon;
mod nprng;
mod pyvcf;
mod pyvolve;
mod modlamp;
mod phenograph;
mod par;

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    pyliftover::register(m)?;
    dendropy::register(m)?;
    obonet::register(m)?;
    seqstat::register(m)?;
    trees::register(m)?;
    newick::register(m)?;
    vcfpy::register(m)?;
    nprng::register(m)?;
    eon::register(m)?;
    pyvcf::register(m)?;
    pyvolve::register(m)?;
    modlamp::register(m)?;
    phenograph::register(m)?;
    Ok(())
}
