//! Pyvolve's ``Evolver._generate_prob_from_unif`` (Pyvolve 1.1, © 2015 Stephanie J. Spielman,
//! BSD-2-Clause): draw ``r = rng.uniform(0, 1)`` and return the first ``i`` whose running
//! sum ``row[0] + ... + row[i]`` (added left to right) is not below ``r``.

use br_nprandom::{uniform, BitSource};

/// The state Pyvolve picks from ``row`` (non-empty), or ``Err(row.len())`` where Pyvolve's
/// loop runs past the end of the row and NumPy raises ``IndexError``. Exactly one draw.
pub fn draw_state<B: BitSource>(b: &mut B, row: &[f64]) -> Result<usize, usize> {
    let r = uniform(b, 0.0, 1.0);
    let mut i = 0;
    let mut sum = row[0];
    while sum < r {
        i += 1;
        if i == row.len() {
            return Err(i);
        }
        sum += row[i];
    }
    Ok(i)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Fixed(Vec<f64>);
    impl BitSource for Fixed {
        fn next_u64(&mut self) -> u64 {
            unreachable!()
        }
        fn next_u32(&mut self) -> u32 {
            unreachable!()
        }
        fn next_f64(&mut self) -> f64 {
            self.0.remove(0)
        }
    }

    #[test]
    fn picks_like_pyvolve() {
        let row = [0.1, 0.2, 0.3, 0.4];
        let mut b = Fixed(vec![0.0, 0.1, 0.1000001, 0.3, 0.6000001, 0.99]);
        let got: Vec<_> = (0..6).map(|_| draw_state(&mut b, &row)).collect();
        // 0.1 + 0.2 == 0.30000000000000004 >= 0.3, so 0.3 picks state 1
        assert_eq!(got, vec![Ok(0), Ok(0), Ok(1), Ok(1), Ok(3), Ok(3)]);
        let mut b = Fixed(vec![0.99995]);
        assert_eq!(draw_state(&mut b, &[0.5, 0.4999]), Err(2));
        let mut b = Fixed(vec![0.5]);
        assert_eq!(draw_state(&mut b, &[f64::NAN, 0.5]), Ok(0));
    }
}
