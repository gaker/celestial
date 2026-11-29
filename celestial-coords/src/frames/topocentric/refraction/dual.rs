// Forward-mode dual numbers: a value and its derivative with respect to one variable (here the
// radius along the ray). Arithmetic on duals applies the chain rule, so a refractivity formula
// evaluated on a dual height profile returns n and dn/dr together.

use std::ops::{Add, Div, Mul, Sub};

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Dual {
    pub(super) value: f64,
    pub(super) derivative: f64,
}

impl Dual {
    pub(super) fn new(value: f64, derivative: f64) -> Self {
        Self { value, derivative }
    }

    pub(super) fn powf(self, exponent: f64) -> Self {
        let lower = libm::pow(self.value, exponent - 1.0);
        Self::new(lower * self.value, exponent * lower * self.derivative)
    }
}

impl Add for Dual {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.value + rhs.value, self.derivative + rhs.derivative)
    }
}

impl Sub for Dual {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.value - rhs.value, self.derivative - rhs.derivative)
    }
}

impl Mul for Dual {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.value * rhs.value,
            self.derivative * rhs.value + self.value * rhs.derivative,
        )
    }
}

impl Div for Dual {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        Self::new(
            self.value / rhs.value,
            (self.derivative * rhs.value - self.value * rhs.derivative) / (rhs.value * rhs.value),
        )
    }
}

impl Add<f64> for Dual {
    type Output = Self;
    fn add(self, rhs: f64) -> Self {
        Self::new(self.value + rhs, self.derivative)
    }
}

impl Sub<f64> for Dual {
    type Output = Self;
    fn sub(self, rhs: f64) -> Self {
        Self::new(self.value - rhs, self.derivative)
    }
}

impl Mul<f64> for Dual {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.value * rhs, self.derivative * rhs)
    }
}

impl Div<f64> for Dual {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.value / rhs, self.derivative / rhs)
    }
}

impl Sub<Dual> for f64 {
    type Output = Dual;
    fn sub(self, rhs: Dual) -> Dual {
        Dual::new(self - rhs.value, -rhs.derivative)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dual_applies_the_product_and_quotient_rules() {
        let x = Dual::new(3.0, 1.0);
        assert_eq!(x * x, Dual::new(9.0, 6.0));
        assert_eq!(Dual::new(1.0, 0.0) / x, Dual::new(1.0 / 3.0, -1.0 / 9.0));
        assert_eq!(1.0 - x * 2.0 + 4.0, Dual::new(-1.0, -2.0));
    }

    #[test]
    fn test_dual_power_rule() {
        assert_eq!(Dual::new(2.0, 1.0).powf(3.0), Dual::new(8.0, 12.0));
    }
}
