// Optional extra search equations motivated by the first certified families.
// They select special subfamilies. They never replace any referee condition.
use crate::eval::{Eval, off};
impl Eval<f64> {
    pub fn shape<const J: bool>(&mut self, q: usize, x: &[f64], level: usize) {
        let n = self.n;
        let s = self.s;
        let h = off(s);
        let b = &x[h..];
        let mut c = [0.; 32];
        for i in 1..s {
            c[i] = x[off(i)..off(i + 1)].iter().sum::<f64>();
        }
        let mut m = self.rows;
        macro_rules! next {
            ($r:expr) => {{
                self.r[m] = $r;
                m += 1;
                let z = &mut self.j[(m - 1) * n..m * n];
                if J {
                    z.fill(0.);
                }
                z
            }};
        }
        // Shifted quadrature moments B(q). Centering cuts the Vandermonde
        // condition number, particularly for nearly coincident nodes.
        for k in 2..q {
            let goal = if k % 2 == 0 {
                0.5_f64.powi(k as i32) / (k + 1) as f64
            } else {
                0.
            };
            let mut r = -goal;
            for i in 0..s {
                r += b[i] * (c[i] - 0.5).powi(k as i32);
            }
            let z = next!(r);
            if J {
                for i in 0..s {
                    let v = (c[i] - 0.5).powi(k as i32 - 1);
                    z[h + i] = v * (c[i] - 0.5);
                    z[off(i)..off(i + 1)].fill(b[i] * v * k as f64);
                }
            }
        }
        let pivot = if q == 8 && level >= 2 { 2 } else { 1 };
        if pivot == 2 {
            let z = next!(b[2]);
            if J {
                z[h + 2] = 1.;
            }
            for i in 3..s {
                let z = next!(x[off(i) + 1]);
                if J {
                    z[off(i) + 1] = 1.;
                }
            }
        }
        if level >= 3 {
            // b^T diag(c-1/2)^l A^k e_pivot = 0 for 1 <= k <= 3,
            // 1 <= l <= 4-k. The adjoint of v -> A v is A^T.
            let mut v = [[0.; 32]; 4];
            v[0][pivot] = 1.;
            for k in 1..=3 {
                for i in 1..s {
                    v[k][i] = (0..i).map(|j| x[off(i) + j] * v[k - 1][j]).sum();
                }
                for l in 1..=4 - k {
                    let mut r = 0.;
                    for i in 0..s {
                        r += b[i] * (c[i] - 0.5).powi(l as i32) * v[k][i];
                    }
                    let row = next!(r);
                    if !J {
                        continue;
                    }
                    let mut adj = [0.; 32];
                    for i in 0..s {
                        let t = (c[i] - 0.5).powi(l as i32 - 1);
                        let d = t * (c[i] - 0.5);
                        row[h + i] = d * v[k][i];
                        row[off(i)..off(i + 1)].fill(l as f64 * t * b[i] * v[k][i]);
                        adj[i] = b[i] * d;
                    }
                    for power in (0..k).rev() {
                        for j in 0..s {
                            let mut y = 0.;
                            for i in j + 1..s {
                                row[off(i) + j] += adj[i] * v[power][j];
                                y += x[off(i) + j] * adj[i];
                            }
                            adj[j] = y;
                        }
                    }
                }
            }
        }
        self.rows = m;
    }
}
