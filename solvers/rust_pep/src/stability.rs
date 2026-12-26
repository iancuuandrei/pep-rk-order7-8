use crate::eval::{alpha, imag};
use crate::num::{DD, Real};

fn horner(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0., |y, &a| y.mul_add(x, a))
}
// Derivative roots split the positive axis into monotonic intervals.
// The bound is Fujiwara's 2 max |a_i/a_n|^(1/(n-i)).
fn roots(c: &[f64]) -> Vec<f64> {
    let n = c.len() - 1;
    if n == 0 {
        return vec![];
    }
    if n == 1 {
        let x = -c[0] / c[1];
        return if x > 0. { vec![x] } else { vec![] };
    }
    let bound = 2.
        * (0..n)
            .map(|i| (c[i] / c[n]).abs().powf(1. / (n - i) as f64))
            .fold(0., f64::max);
    let deriv = (1..=n).map(|i| c[i] * i as f64).collect::<Vec<_>>();
    let mut lo = 0.;
    let mut y = c[0];
    let mut ans = vec![];
    for hi in roots(&deriv)
        .into_iter()
        .filter(|&x| x < bound)
        .chain([bound])
    {
        let z = horner(c, hi);
        if y.signum() != z.signum() && y != 0. && z != 0. {
            let (mut a, mut b) = (lo, hi);
            for _ in 0..180 {
                let t = 0.5 * (a + b);
                if t == a || t == b {
                    break;
                }
                if horner(c, t).signum() == y.signum() {
                    a = t
                } else {
                    b = t
                }
            }
            ans.push(0.5 * (a + b));
        } else if z == 0. {
            ans.push(hi)
        }
        lo = hi;
        y = z;
    }
    ans
}
pub fn stability(s: usize, x: &[DD]) -> (f64, f64, usize) {
    let (a, _) = alpha(s, x);
    let mut d: Vec<_> = (1..=s).map(|m| imag(&a, m).hi()).collect();
    let Some(m) = d.iter().position(|v| v.abs() > 1e-20) else {
        return (0., 0., 0);
    };
    if d[m] > 0. {
        return (0., d[m], 2 * m + 2);
    }
    while d.len() > m + 1 && d.last().unwrap().abs() < 1e-30 {
        d.pop();
    }
    let v = roots(&d[m..])
        .into_iter()
        .find(|&x| x > 1e-15)
        .unwrap_or(f64::INFINITY)
        .sqrt()
        / s as f64;
    (v, d[m], 2 * m + 2)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rk4() {
        let x = ["1/2", "0", "1/2", "0", "0", "1", "1/6", "1/3", "1/3", "1/6"].map(DD::parse);
        let (v, d, p) = stability(4, &x);
        assert_eq!(p, 6);
        assert!(d < 0.);
        assert!((v - 0.5_f64.sqrt()).abs() < 1e-14);
    }
}
