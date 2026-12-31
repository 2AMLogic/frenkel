//! Sum column densities exactly before rounding to binary64. Rounding a
//! repeated clean density separately can make replacing one copy with a
//! larger defective density *lower* the stack current at a voltage bound.

use super::StackError;

// In units of the smallest subnormal, a finite f64 is below 2^2098.
// The lattice has fewer than 2^32 columns, so 67 base-2^32 digits suffice.
const DIGITS: usize = (2098_usize + 32).div_ceil(32);
const MASK: i128 = u32::MAX as i128;

pub(super) struct ColumnSum {
    digits: [i128; DIGITS],
}

impl Default for ColumnSum {
    fn default() -> Self {
        Self {
            digits: [0; DIGITS],
        }
    }
}

impl ColumnSum {
    pub(super) fn add(&mut self, density: f64, count: u32) -> Result<(), StackError> {
        if !density.is_finite() {
            return Err(StackError::NonFiniteCurrent);
        }
        let bits = density.abs().to_bits();
        let exponent = (bits >> 52) as usize;
        let fraction = bits & ((1 << 52) - 1);
        // Subnormals have no implicit leading bit and share the unit of
        // the smallest normals (2^-1074).
        let significand = fraction | (u64::from(exponent != 0) << 52);
        let shift = exponent.saturating_sub(1);
        // 53 significand bits + 32 count bits + at most 31 alignment bits
        // fit even if every column contributes to the same digit.
        let term = (i128::from(significand) * i128::from(count)) << (shift % 32);
        self.digits[shift / 32] += if density.is_sign_negative() {
            -term
        } else {
            term
        };
        Ok(())
    }

    pub(super) fn rounded(mut self) -> f64 {
        for i in 0..DIGITS - 1 {
            self.digits[i + 1] += self.digits[i] >> 32;
            self.digits[i] &= MASK;
        }
        if self.digits[DIGITS - 1] < 0 {
            // Also support signed densities from a caller-supplied mechanism.
            self.digits.iter_mut().for_each(|d| *d = -*d);
            return -self.rounded();
        }
        let Some(top) = self.digits.iter().rposition(|&d| d != 0) else {
            return 0.0;
        };
        let first = top.saturating_sub(2);
        let leading = self.digits[first..=top]
            .iter()
            .rev()
            .fold(0, |n, &digit| (n << 32) | digit);
        // When digits are omitted we retain at least 65 leading bits. The
        // low bit records any discarded remainder, enough to distinguish
        // a tie from a value just above it when converting to 53 bits.
        let sticky = self.digits[..first].iter().any(|&d| d != 0);
        #[allow(clippy::cast_precision_loss)]
        let rounded = (leading | i128::from(sticky)) as f64;
        // One digit at index k is in units of 2^(32k - 1074). Split the
        // exact power-of-two scaling so powi never underflows.
        rounded * f64::EPSILON * 2.0_f64.powi(32 * first as i32 - 1022)
    }
}

#[cfg(test)]
mod tests {
    use super::ColumnSum;
    use proptest::prelude::*;

    fn sum(terms: &[(f64, u32)]) -> f64 {
        let mut sum = ColumnSum::default();
        for &(density, count) in terms {
            sum.add(density, count).unwrap();
        }
        sum.rounded()
    }

    #[test]
    fn a_distant_low_bit_breaks_a_rounding_tie() {
        let half_ulp = f64::EPSILON / 2.0;
        let tiny = f64::from_bits(1);
        assert_eq!(sum(&[(1.0, 1), (half_ulp, 1)]), 1.0);
        assert_eq!(
            sum(&[(tiny, 1), (1.0, 1), (half_ulp, 1)]),
            1.0_f64.next_up()
        );
        assert_eq!(sum(&[(1.0, 1), (tiny, 1), (-1.0, 1)]), tiny);
        assert_eq!(sum(&[(-tiny, 1), (1.0, 1), (-1.0, 1)]), -tiny);
    }

    #[test]
    fn sums_round_at_the_normal_and_overflow_boundaries() {
        let tiny = f64::from_bits(1);
        let min_normal = f64::MIN_POSITIVE;
        assert_eq!(sum(&[(min_normal.next_down(), 1), (tiny, 1)]), min_normal);
        // MAX + half an ulp rounds to infinity. Subtracting even the
        // smallest subnormal puts it back on the finite side of the tie.
        let half_ulp = (f64::MAX - f64::MAX.next_down()) / 2.0;
        assert_eq!(sum(&[(f64::MAX, 1), (half_ulp, 1)]), f64::INFINITY);
        assert_eq!(sum(&[(f64::MAX, 1), (half_ulp, 1), (-tiny, 1)]), f64::MAX);
    }

    proptest! {
        // Fused multiply-add supplies an independent, singly rounded oracle
        // for a repeated background column and one different column.
        #[test]
        fn mixed_columns_match_fused_multiply_add(
            clean_bits: u64, other_bits: u64, count in 0..u32::MAX,
        ) {
            let clean = f64::from_bits(clean_bits);
            let other = f64::from_bits(other_bits);
            prop_assume!(clean.is_finite() && other.is_finite());
            let expected = clean.mul_add(f64::from(count), other);
            prop_assert_eq!(sum(&[(clean, count), (other, 1)]), expected);
        }
    }
}
