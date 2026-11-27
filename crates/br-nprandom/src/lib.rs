//! ``numpy.random.Generator`` draws on top of a raw bit generator
//! (numpy/random/src/distributions/distributions.c, © NumPy developers, BSD-3-Clause):
//! ``random()``, ``uniform(low, high)``, ``integers(0, n)`` (unmasked Lemire) and
//! ``exponential(scale)`` (ziggurat). The raw ``next_*`` functions come from the bit
//! generator itself.

mod ziggurat;

use crate::ziggurat::{FE_DOUBLE, KE_DOUBLE, WE_DOUBLE};

/// Raw output of a NumPy bit generator (``bitgen_t``).
pub trait BitSource {
    fn next_u64(&mut self) -> u64;
    fn next_u32(&mut self) -> u32;
    fn next_f64(&mut self) -> f64;
}

const ZIGGURAT_EXP_R: f64 = 7.697_117_470_131_05;

/// ``Generator.random()``
#[inline]
pub fn random<B: BitSource>(b: &mut B) -> f64 {
    b.next_f64()
}

/// ``Generator.uniform(low, high)`` for finite ``high - low``: ``random_uniform(bitgen,
/// low, high - low)``.
#[inline]
pub fn uniform<B: BitSource>(b: &mut B, low: f64, range: f64) -> f64 {
    low + range * b.next_f64()
}

/// ``Generator.integers(0, n)`` for ``n >= 1`` (``random_bounded_uint64_fill`` with
/// ``off = 0``, ``rng = n - 1``, ``use_masked = false``, one value).
pub fn integers<B: BitSource>(b: &mut B, n: u64) -> u64 {
    let rng = n - 1;
    if rng == 0 {
        0
    } else if rng <= 0xFFFF_FFFF {
        if rng == 0xFFFF_FFFF {
            b.next_u32() as u64
        } else {
            let rng = rng as u32;
            let excl = rng + 1;
            let mut m = (b.next_u32() as u64) * (excl as u64);
            let mut leftover = m as u32;
            if leftover < excl {
                let threshold = (u32::MAX - rng) % excl;
                while leftover < threshold {
                    m = (b.next_u32() as u64) * (excl as u64);
                    leftover = m as u32;
                }
            }
            m >> 32
        }
    } else if rng == u64::MAX {
        b.next_u64()
    } else {
        let excl = rng + 1;
        let mut m = (b.next_u64() as u128) * (excl as u128);
        let mut leftover = m as u64;
        if leftover < excl {
            let threshold = (u64::MAX - rng) % excl;
            while leftover < threshold {
                m = (b.next_u64() as u128) * (excl as u128);
                leftover = m as u64;
            }
        }
        (m >> 64) as u64
    }
}

/// ``random_standard_exponential``
pub fn standard_exponential<B: BitSource>(b: &mut B) -> f64 {
    loop {
        let mut ri = b.next_u64();
        ri >>= 3;
        let idx = (ri & 0xFF) as usize;
        ri >>= 8;
        let x = ri as f64 * WE_DOUBLE[idx];
        if ri < KE_DOUBLE[idx] {
            return x;
        }
        if idx == 0 {
            return ZIGGURAT_EXP_R - (-b.next_f64()).ln_1p();
        } else if (FE_DOUBLE[idx - 1] - FE_DOUBLE[idx]) * b.next_f64() + FE_DOUBLE[idx] < (-x).exp() {
            return x;
        }
    }
}

/// ``Generator.exponential(scale)``
#[inline]
pub fn exponential<B: BitSource>(b: &mut B, scale: f64) -> f64 {
    scale * standard_exponential(b)
}
