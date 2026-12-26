use crate::num::Real;
use crate::spec::{Mode, Op, Spec, Tree};

#[inline(always)]
pub fn off(i: usize) -> usize {
    i * i.saturating_sub(1) / 2
}

#[inline(always)]
pub fn axpy<T: Real>(dest: &mut [T], w: T, other: &[T]) {
    assert_eq!(dest.len(), other.len());
    for (a, &b) in dest.iter_mut().zip(other) {
        *a = w.madd(b, *a);
    }
}
#[inline(always)]
fn prod<T: Real>(dst: &mut [T], a: T, b: T, da: &[T], db: &[T]) {
    assert_eq!(da.len(), dst.len());
    assert_eq!(db.len(), dst.len());
    for ((d, &x), &y) in dst.iter_mut().zip(da).zip(db) {
        *d = b.madd(x, a * y);
    }
}

pub struct Eval<T> {
    pub s: usize,
    pub n: usize,
    phi: Vec<T>,
    dp: Vec<T>,
    u: Vec<T>,
    du: Vec<T>,
    pub r: Vec<T>,
    pub j: Vec<T>,
    pub rows: usize,
    pub calls: usize,
    pub jac_calls: usize,
}
impl<T: Real> Eval<T> {
    pub fn new(s: usize, spec: &Spec<T>) -> Self {
        let n = off(s) + s;
        let t = spec.trees.len();
        let k = t + spec.ops.len();
        let m = spec.eq.len() + 4 * s + 24;
        Self {
            s,
            n,
            phi: vec![T::Z; t * s],
            dp: vec![T::Z; t * s * off(s)],
            u: vec![T::Z; k],
            du: vec![T::Z; k * n],
            r: vec![T::Z; m],
            j: vec![T::Z; m * n],
            rows: 0,
            calls: 0,
            jac_calls: 0,
        }
    }
    // A branch tree with children [a, b, ...] is the componentwise
    // product of trees [a] and [b,...]. A unary tree already IS A phi.
    // Only the first i(i+1)/2 stage parameters can affect row i.
    pub fn run<const J: bool>(&mut self, spec: &Spec<T>, mode: Mode, x: &[T]) {
        self.calls += 1;
        self.jac_calls += J as usize;
        let s = self.s;
        let n = self.n;
        let h = off(s);
        let b = &x[h..];
        assert_eq!(b.len(), s);
        let phi = &mut self.phi;
        let dp = &mut self.dp;
        let u = &mut self.u;
        let du = &mut self.du;
        for (t, tree) in spec.trees.iter().enumerate() {
            let at = t * s;
            let mut ut = T::Z;
            let utj = &mut du[t * n..(t + 1) * n];
            if J {
                utj[..h].fill(T::Z);
            }
            for i in 0..s {
                let row = at + i;
                let k = off(i + 1);
                let mut v = T::O;
                match *tree {
                    Tree::One => {}
                    Tree::Apply(child) => {
                        v = T::Z;
                        let start = off(i);
                        let (before, mine) = dp.split_at_mut(row * h);
                        if J {
                            mine[..start].fill(T::Z);
                        }
                        for j in 0..i {
                            let a = x[start + j];
                            let src = child * s + j;
                            v = a.madd(phi[src], v);
                            if J {
                                let l = off(j + 1);
                                axpy(&mut mine[..l], a, &before[src * h..src * h + l]);
                                mine[start + j] = phi[src];
                            }
                        }
                    }
                    Tree::Product(t1, t2) => {
                        let a = t1 * s + i;
                        let c = t2 * s + i;
                        v = phi[a] * phi[c];
                        if J {
                            let (before, mine) = dp.split_at_mut(row * h);
                            prod(
                                &mut mine[..k],
                                phi[a],
                                phi[c],
                                &before[a * h..a * h + k],
                                &before[c * h..c * h + k],
                            );
                        }
                    }
                }
                phi[row] = v;
                ut = b[i].madd(v, ut);
                if J {
                    axpy(&mut utj[..k], b[i], &dp[row * h..row * h + k]);
                    utj[h + i] = v;
                }
            }
            u[t] = ut;
        }
        let nt = spec.trees.len();
        for (idx, op) in spec.ops.iter().enumerate() {
            let i = nt + idx;
            let (before, mine) = du.split_at_mut(i * n);
            match op {
                Op::Product(a, b) => {
                    u[i] = u[*a] * u[*b];
                    if J {
                        prod(
                            &mut mine[..n],
                            u[*a],
                            u[*b],
                            &before[a * n..a * n + n],
                            &before[b * n..b * n + n],
                        );
                    }
                }
                Op::Linear(terms) => {
                    let mut y = T::Z;
                    if J {
                        mine[..n].fill(T::Z);
                    }
                    for &(j, w) in terms {
                        y = w.madd(u[j], y);
                        if J {
                            axpy(&mut mine[..n], w, &before[j * n..j * n + n]);
                        }
                    }
                    u[i] = y;
                }
            }
        }
        for (i, eq) in spec.eq.iter().enumerate() {
            let mut r = eq.offset;
            let row = &mut self.j[i * n..(i + 1) * n];
            if J {
                row.fill(T::Z);
            }
            for &(j, w) in &eq.terms {
                r = w.madd(u[j], r);
                if J {
                    axpy(row, w, &du[j * n..j * n + n]);
                }
            }
            self.r[i] = r;
        }
        self.rows = spec.eq.len();
        if mode != Mode::Free {
            self.structure::<J>(x, mode);
        }
    }
    fn structure<const J: bool>(&mut self, x: &[T], mode: Mode) {
        let s = self.s;
        let n = self.n;
        let h = off(s);
        let b = &x[h..];
        let c = &self.phi[s..2 * s];
        let mut m = self.rows;
        macro_rules! next {
            ($r:expr) => {{
                self.r[m] = $r;
                m += 1;
                let z = &mut self.j[(m - 1) * n..m * n];
                if J {
                    z.fill(T::Z);
                }
                z
            }};
        }
        if mode.c2() {
            let z = next!(b[1]);
            if J {
                z[h + 1] = T::O;
            }
            for power in 2..=if mode == Mode::C3D1 { 3 } else { 2 } {
                for i in 2..s {
                    let v = if power == 2 { c[i] } else { c[i] * c[i] };
                    let mut r = -(v * c[i] / T::of(power as f64));
                    for j in 0..i {
                        let y = if power == 2 { c[j] } else { c[j] * c[j] };
                        r = x[off(i) + j].madd(y, r);
                    }
                    let z = next!(r);
                    if J {
                        for j in 0..i {
                            let a = x[off(i) + j];
                            let (y, d) = if power == 2 {
                                (c[j], a)
                            } else {
                                (c[j] * c[j], (c[j] + c[j]) * a)
                            };
                            z[off(i) + j] = y - v;
                            z[off(j)..off(j + 1)].fill(d);
                        }
                    }
                }
            }
        }
        if mode.d1() {
            for j in 0..s {
                let mut r = b[j] * (c[j] - T::O);
                for i in j + 1..s {
                    r = x[off(i) + j].madd(b[i], r);
                }
                let z = next!(r);
                if J {
                    z[h + j] = c[j] - T::O;
                    z[off(j)..off(j + 1)].fill(b[j]);
                    for i in j + 1..s {
                        z[h + i] = x[off(i) + j];
                        z[off(i) + j] = b[i];
                    }
                }
            }
        }
        if mode == Mode::Sym {
            for i in 0..s.div_ceil(2) {
                let j = s - 1 - i;
                let z = next!(c[i] + c[j] - T::O);
                if J {
                    z[off(i)..off(i + 1)].fill(if i == j { T::of(2.) } else { T::O });
                    if i != j {
                        z[off(j)..off(j + 1)].fill(T::O);
                    }
                }
                if i != j {
                    let z = next!(b[i] - b[j]);
                    if J {
                        z[h + i] = T::O;
                        z[h + j] = -T::O;
                    }
                }
            }
        }
        self.rows = m;
    }
}

// R(z) = 1 + sum b^T A^(k-1) e z^k. Optionally add a soft objective for
// the first coefficient beyond the guaranteed energy order, via its adjoint.
pub fn alpha<T: Real>(s: usize, x: &[T]) -> (Vec<T>, Vec<T>) {
    let h = off(s);
    let mut a = vec![T::O; s + 1];
    let mut v = vec![T::O; s * s];
    for k in 0..s {
        a[k + 1] = T::Z;
        for i in 0..s {
            a[k + 1] = x[h + i].madd(v[k * s + i], a[k + 1]);
        }
        if k + 1 == s {
            break;
        }
        for i in 0..s {
            let mut y = T::Z;
            for j in 0..i {
                y = x[off(i) + j].madd(v[k * s + j], y);
            }
            v[(k + 1) * s + i] = y;
        }
    }
    (a, v)
}
pub fn imag<T: Real>(a: &[T], k: usize) -> T {
    let s = a.len() - 1;
    let mut d = T::Z;
    for i in (2 * k).saturating_sub(s)..=s.min(2 * k) {
        let y = a[i] * a[2 * k - i];
        d = if (i + k) % 2 == 0 { d + y } else { d - y };
    }
    d
}
impl Eval<f64> {
    pub fn encourage<const J: bool>(&mut self, q: usize, x: &[f64], strength: f64) {
        let goal = if q / 2 + 1 == 4 { 1e-5 } else { 2e-7 };
        self.imag_point::<J>(q, x, strength, 0., goal, false);
    }
    // Work with the deflated imaginary polynomial. Coefficients through
    // degree q are forced to vanish by the PEP equations, so we can target
    // a root at y without differentiating a nearly cancelling |R|^2 - 1.
    pub fn imag_point<const J: bool>(
        &mut self,
        q: usize,
        x: &[f64],
        strength: f64,
        y: f64,
        goal: f64,
        equality: bool,
    ) {
        let s = self.s;
        let h = off(s);
        let n = self.n;
        let m = q / 2 + 1;
        let (a, v) = alpha(s, x);
        let t = y * y;
        let last = if y == 0. { m } else { s };
        let r = goal + (m..=last).rev().fold(0., |acc, k| t * acc + imag(&a, k));
        let row = self.rows;
        self.r[row] = strength * if equality { r } else { r.max(0.) };
        self.rows += 1;
        if !J {
            return;
        }
        let z = &mut self.j[row * n..(row + 1) * n];
        z.fill(0.);
        if !equality && r <= 0. {
            return;
        }
        let mut adj = vec![0.; s];
        for k in (0..s).rev() {
            let mut w = 0.;
            for h in (m..=last).rev() {
                w *= t;
                if k < 2 * h && 2 * h - k - 1 <= s {
                    w += 2.
                        * strength
                        * a[2 * h - k - 1]
                        * if (h + k + 1) % 2 == 0 { 1. } else { -1. };
                }
            }
            for i in 0..s {
                z[h + i] += w * v[k * s + i];
                adj[i] += w * x[h + i];
            }
            if k == 0 {
                break;
            }
            // A^T is strictly upper, so entries can be advanced in place.
            for j in 0..s {
                let mut y = 0.;
                for i in j + 1..s {
                    z[off(i) + j] += adj[i] * v[(k - 1) * s + j];
                    y += x[off(i) + j] * adj[i];
                }
                adj[j] = y;
            }
        }
    }
}
