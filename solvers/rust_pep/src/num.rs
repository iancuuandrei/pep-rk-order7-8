use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Real:
    Copy
    + Default
    + Send
    + Sync
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    const Z: Self;
    const O: Self;
    fn of(x: f64) -> Self;
    fn hi(self) -> f64;
    fn sqrt(self) -> Self;
    fn madd(self, y: Self, z: Self) -> Self {
        self * y + z
    }
}
impl Real for f64 {
    const Z: Self = 0.;
    const O: Self = 1.;
    #[inline]
    fn of(x: f64) -> Self {
        x
    }
    #[inline]
    fn hi(self) -> f64 {
        self
    }
    #[inline]
    fn sqrt(self) -> Self {
        self.sqrt()
    }
    #[inline]
    fn madd(self, y: Self, z: Self) -> Self {
        self.mul_add(y, z)
    }
}

#[derive(Copy, Clone, Default, Debug)]
pub struct DD(pub f64, pub f64);
#[inline]
fn quick(a: f64, b: f64) -> DD {
    let c = a + b;
    DD(c, b - (c - a))
}
#[inline]
fn sum(a: f64, b: f64) -> DD {
    let c = a + b;
    let r = c - a;
    DD(c, (a - (c - r)) + (b - r))
}
impl Neg for DD {
    type Output = DD;
    #[inline]
    fn neg(self) -> DD {
        DD(-self.0, -self.1)
    }
}
impl Add for DD {
    type Output = DD;
    #[inline]
    fn add(self, b: DD) -> DD {
        let s = sum(self.0, b.0);
        let t = sum(self.1, b.1);
        let p = quick(s.0, s.1 + t.0);
        quick(p.0, p.1 + t.1)
    }
}
impl Sub for DD {
    type Output = DD;
    #[inline]
    fn sub(self, b: DD) -> DD {
        self + (-b)
    }
}
impl Mul for DD {
    type Output = DD;
    #[inline]
    fn mul(self, b: DD) -> DD {
        let p = self.0 * b.0;
        let err = self.0.mul_add(b.0, -p);
        quick(p, self.0.mul_add(b.1, self.1.mul_add(b.0, err)))
    }
}
impl Div for DD {
    type Output = DD;
    #[inline]
    fn div(self, b: DD) -> DD {
        let a = DD::of(self.0 / b.0);
        let r = self - a * b;
        let c = DD::of(r.0 / b.0);
        let d = DD::of((r - c * b).0 / b.0);
        a + (c + d)
    }
}
impl Real for DD {
    const Z: Self = DD(0., 0.);
    const O: Self = DD(1., 0.);
    #[inline]
    fn of(x: f64) -> DD {
        DD(x, 0.)
    }
    #[inline]
    fn hi(self) -> f64 {
        self.0
    }
    #[inline]
    fn sqrt(self) -> DD {
        if self.0 == 0. {
            return self;
        }
        let a = DD::of(self.0.sqrt());
        a + (self - a * a) / (a + a)
    }
}

impl DD {
    // Decimal expansion by exact integer alignment of both binary64 words.
    // Keep more digits than either word pair warrants to avoid decimal roundoff
    // influencing the independent high-precision residual check.
    pub fn decimal(self) -> String {
        use num_bigint::BigInt;
        fn parts(a: f64) -> (BigInt, i32) {
            let bits = a.to_bits();
            let e = ((bits >> 52) & 2047) as i32;
            let m = ((bits & ((1u64 << 52) - 1)) | if e > 0 { 1u64 << 52 } else { 0 }) as i64;
            (BigInt::from(if a < 0. { -m } else { m }), e.max(1) - 1075)
        }
        assert!(self.0.is_finite() && self.1.is_finite());
        if self.0 == 0. && self.1 == 0. {
            return "0".into();
        }
        let (a, ae) = parts(self.0);
        let (b, be) = parts(self.1);
        let e = if self.1 == 0. { ae } else { ae.min(be) };
        let mut m = (a << ((ae - e) as usize)) + (b << ((be - e).max(0) as usize));
        if e >= 0 {
            return (m << (e as usize)).to_string();
        }
        m *= BigInt::from(5).pow((-e) as u32);
        let raw = m.to_string();
        let body = raw.trim_start_matches('-');
        let prefix = if raw.starts_with('-') { "-" } else { "" };
        let exponent = e + body.len() as i32 - 1;
        let tail = body[1..body.len().min(42)].trim_end_matches('0');
        if tail.is_empty() {
            format!("{}{}e{}", prefix, &body[..1], exponent)
        } else {
            format!("{}{}.{}e{}", prefix, &body[..1], tail, exponent)
        }
    }
    pub fn parse(raw: &str) -> Self {
        if let Some((a, b)) = raw.split_once('/') {
            return Self::parse(a) / Self::parse(b);
        }
        let s = raw.trim();
        let (m, e) = s
            .split_once(['e', 'E'])
            .map(|(m, e)| (m, e.parse::<i32>().unwrap()))
            .unwrap_or((s, 0));
        let exp = e - m
            .split_once('.')
            .map(|(_, tail)| tail.len() as i32)
            .unwrap_or(0);
        let mut n = DD::Z;
        for c in m
            .trim_start_matches(['-', '+'])
            .chars()
            .filter(|&c| c != '.')
        {
            n = n * DD::of(10.) + DD::of(c.to_digit(10).unwrap() as f64);
        }
        let mut base = DD::of(10.);
        let mut scale = DD::O;
        let mut k = exp.unsigned_abs();
        while k > 0 {
            if k & 1 != 0 {
                scale = scale * base;
            }
            k >>= 1;
            if k != 0 {
                base = base * base;
            }
        }
        n = if exp >= 0 { n * scale } else { n / scale };
        if s.starts_with('-') { -n } else { n }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn precision() {
        let a = DD::O / DD::of(7.);
        assert!(((a * DD::of(7.) - DD::O).0).abs() < 2e-32);
        let b = DD::of(17.).sqrt();
        assert!((b * b - DD::of(17.)).0.abs() < 5e-31);
        for x in [
            a,
            -b,
            DD::parse("3.00000000000000000000000000001e-9"),
            DD::of(0.5),
        ] {
            assert!((DD::parse(&x.decimal()) - x).0.abs() < x.0.abs() * 1e-30);
        }
    }
}
