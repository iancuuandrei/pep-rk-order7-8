use crate::eval::{Eval, axpy};
use crate::num::{DD, Real};
use crate::spec::{Mode, Spec};

pub fn max_abs<T: Real>(x: &[T]) -> f64 {
    x.iter().fold(0., |m, z| {
        let a = z.hi().abs();
        if a.is_finite() {
            m.max(a)
        } else {
            f64::INFINITY
        }
    })
}
pub fn norm2<T: Real>(x: &[T]) -> f64 {
    x.iter().map(|z| z.hi() * z.hi()).sum()
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).fold(0., |v, (&a, &b)| a.mul_add(b, v))
}

// Form only the upper triangle of J^T J and -J^T r with long contiguous
// multiply-adds. The same factor is reused for nonlinear defect corrections.
fn normal(h: &mut [f64], g: &mut [f64], a: &[f64], r: &[f64], x: &[f64], reg2: f64) {
    let n = g.len();
    h.fill(0.);
    for i in 0..n {
        g[i] = -reg2 * x[i];
    }
    for (row, &y) in a.chunks_exact(n).zip(r) {
        axpy(g, -y, row);
        for i in 0..n {
            axpy(&mut h[i * n + i..(i + 1) * n], row[i], &row[i..]);
        }
    }
}
fn factor(a: &mut [f64], n: usize, damping: f64) -> bool {
    for k in 0..n {
        let (top, bot) = a.split_at_mut((k + 1) * n);
        let row = &mut top[k * n..];
        let d = row[k] + damping;
        if !(d > 0. && d.is_finite()) {
            return false;
        }
        let scale = d.sqrt().recip();
        row[k] = scale;
        for v in &mut row[k + 1..] {
            *v *= scale;
        }
        for (i, dst) in bot.chunks_exact_mut(n).enumerate() {
            let j = i + k + 1;
            axpy(&mut dst[j..], -row[j], &row[j..]);
        }
    }
    true
}
fn solve(a: &[f64], x: &mut [f64]) {
    let n = x.len();
    for (i, row) in a.chunks_exact(n).enumerate() {
        x[i] *= row[i];
        let d = -x[i];
        axpy(&mut x[i + 1..], d, &row[i + 1..]);
    }
    for (i, row) in a.chunks_exact(n).enumerate().rev() {
        x[i] = (x[i] - dot(&row[i + 1..], &x[i + 1..])) * row[i];
    }
}
fn weights<T: Real>(sp: &Spec<T>, scale: f64) -> Vec<f64> {
    let mut w: Vec<f64> = vec![];
    let fac: [f64; 9] = [1., 1., 2., 6., 24., 120., 720., 5040., 40320.];
    for eq in &sp.eq {
        let v: f64 = if eq.order <= sp.p {
            fac[eq.order].min(24.)
        } else {
            fac[eq.order]
        };
        w.push(v.powf(scale));
    }
    // Structural rows are independent constraints; scaling does not alter
    // their zero set. One extra row is reserved for the stability objective.
    w.resize(w.len() + 200, 1.);
    w
}
#[derive(Clone, Copy)]
pub struct Params {
    pub radius: f64,
    pub shape: usize,
    pub steps: usize,
    pub scale: f64,
    pub reg: f64,
    pub imag: f64,
    pub corrections: usize,
    pub mu: f64,
    pub cap: f64,
}
fn eval_cost<const J: bool>(
    ev: &mut Eval<f64>,
    spec: &Spec<f64>,
    mode: Mode,
    x: &[f64],
    w: &[f64],
    par: Params,
) -> f64 {
    ev.run::<J>(spec, mode, x);
    if par.shape > 0 {
        ev.shape::<J>(spec.q, x, par.shape);
    }
    if par.imag > 0. {
        ev.encourage::<J>(spec.q, x, par.imag);
    }
    if par.radius > 0. {
        let y = ev.s as f64 * par.radius;
        let strength = if spec.q == 8 { 200. } else { 12. };
        for u in [0., 0.52, 0.80, 0.945] {
            ev.imag_point::<J>(spec.q, x, strength, y * u, 1e-9 / strength, false);
        }
        ev.imag_point::<J>(spec.q, x, strength, y, 0., true);
    }
    let n = ev.n;
    for (i, (r, &t)) in ev.r[..ev.rows].iter_mut().zip(w).enumerate() {
        *r *= t;
        if J {
            for z in &mut ev.j[i * n..(i + 1) * n] {
                *z *= t;
            }
        }
    }
    norm2(&ev.r[..ev.rows]) + par.reg * par.reg * norm2(x)
}
pub fn minimize(
    ev: &mut Eval<f64>,
    spec: &Spec<f64>,
    mode: Mode,
    x: &mut [f64],
    par: Params,
) -> f64 {
    let n = x.len();
    let w = weights(spec, par.scale);
    let mut h = vec![0.; n * n];
    let mut a = h.clone();
    let mut g = vec![0.; n];
    let mut dx = g.clone();
    let mut trial = g.clone();
    let mut correction = g.clone();
    let reg2 = par.reg * par.reg;
    let mut mu = par.mu;
    let mut stagnant = 0;
    let mut last = f64::INFINITY;
    for _ in 0..par.steps {
        let cost = eval_cost::<true>(ev, spec, mode, x, &w, par);
        last = cost;
        if cost < 1e-28 || !cost.is_finite() {
            break;
        }
        let m = ev.rows;
        normal(&mut h, &mut g, &ev.j[..m * n], &ev.r[..m], x, reg2);
        let diagonal = (0..n).map(|k| h[k * n + k]).fold(0., f64::max);
        if mu < 0. {
            mu = (-mu * diagonal).max(1e-15);
        }
        let mut accepted = false;
        for _ in 0..14 {
            a.copy_from_slice(&h);
            if !factor(&mut a, n, mu + reg2) {
                mu = (mu * 10.).max(1e-17 * diagonal);
                continue;
            }
            dx.copy_from_slice(&g);
            solve(&a, &mut dx);
            let d2 = norm2(&dx);
            if !d2.is_finite() || d2 > 64. {
                mu *= 5.;
                continue;
            }
            let pred = dot(&g, &dx) + mu * d2;
            for k in 0..n {
                trial[k] = x[k] + dx[k];
            }
            if max_abs(&trial) > par.cap {
                mu *= 5.;
                continue;
            }
            let mut next = eval_cost::<false>(ev, spec, mode, &trial, &w, par);
            // Correct the nonlinear component orthogonal to the local level
            // set. This permits much larger steps along long narrow valleys.
            for _ in 0..par.corrections {
                if next < cost - 0.8 * pred || !next.is_finite() || next > cost * 1e8 {
                    break;
                }
                for k in 0..n {
                    correction[k] = -reg2 * trial[k];
                }
                for (row, &y) in ev.j.chunks_exact(n).zip(&ev.r[..m]) {
                    axpy(&mut correction, -y, row);
                }
                solve(&a, &mut correction);
                if norm2(&correction) > 0.20 * d2 {
                    break;
                }
                for k in 0..n {
                    trial[k] += correction[k];
                }
                let c = eval_cost::<false>(ev, spec, mode, &trial, &w, par);
                if c >= next || !c.is_finite() || max_abs(&trial) > par.cap {
                    for k in 0..n {
                        trial[k] -= correction[k];
                    }
                    break;
                }
                next = c;
            }
            if next < cost {
                accepted = true;
                let rho = (cost - next) / pred.max(1e-300);
                mu = (mu
                    * if rho > 0.93 {
                        0.24
                    } else if rho > 0.65 {
                        0.58
                    } else if rho < 0.15 {
                        2.5
                    } else {
                        1.
                    })
                .max(1e-28);
                x.copy_from_slice(&trial);
                last = next;
                if cost - next < cost * 1e-11 || d2 < 1e-28 {
                    stagnant += 1;
                } else {
                    stagnant = 0;
                }
                break;
            }
            mu *= if next > cost * 3. { 8. } else { 3. };
        }
        if !accepted || stagnant >= 6 {
            break;
        }
    }
    last.sqrt()
}

// Double-double column-pivoted Householder QR, with rank revelation for
// square, overdetermined and underdetermined tableaux. No condition-number
// squaring. The free variables in a rank-deficient step are held fixed.
fn qr(j: &[DD], res: &[DD], n: usize, w: &[f64], damp: f64, cut: f64) -> Vec<DD> {
    let m = res.len();
    let l = if damp > 0. { m + n } else { m };
    let mut cols = vec![DD::Z; l * n];
    let mut rhs = vec![DD::Z; l];
    let mut perm = (0..n).collect::<Vec<_>>();
    for i in 0..m {
        let t = DD::of(w[i]);
        rhs[i] = -res[i] * t;
        for k in 0..n {
            cols[k * l + i] = j[i * n + k] * t;
        }
    }
    if damp > 0. {
        for k in 0..n {
            cols[k * l + m + k] = DD::of(damp);
        }
    }
    let mut rank = 0;
    let mut tol = 0.;
    let inner = |a: &[DD], b: &[DD]| a.iter().zip(b).fold(DD::Z, |s, (&x, &y)| s + x * y);
    for k in 0..n.min(l) {
        let mut best = 0.;
        let mut p = k;
        for i in k..n {
            let z = norm2(&cols[i * l + k..(i + 1) * l]);
            if z > best {
                best = z;
                p = i;
            }
        }
        if k == 0 {
            tol = best * cut * cut;
        }
        if best <= tol || !best.is_finite() {
            break;
        }
        perm.swap(k, p);
        for i in 0..l {
            cols.swap(k * l + i, p * l + i);
        }
        let (left, right) = cols.split_at_mut((k + 1) * l);
        let col = &mut left[k * l + k..];
        let sign = if col[0].0 < 0. { DD::O } else { -DD::O };
        let alpha = inner(col, col).sqrt() * sign;
        col[0] = col[0] - alpha;
        let tau = DD::O / (alpha * col[0]);
        for row in right.chunks_exact_mut(l) {
            let z = inner(col, &row[k..]) * tau;
            axpy(&mut row[k..], z, col);
        }
        let z = inner(col, &rhs[k..]) * tau;
        axpy(&mut rhs[k..], z, col);
        col[0] = alpha;
        rank += 1;
    }
    let mut x = vec![DD::Z; n];
    for i in (0..rank).rev() {
        let val = rhs[i] / cols[i * l + i];
        x[perm[i]] = val;
        axpy(&mut rhs[..i], -val, &cols[i * l..i * l + i]);
    }
    x
}
pub fn polish(ev: &mut Eval<DD>, sp: &Spec<DD>, mode: Mode, x: &mut [DD], steps: usize) -> usize {
    let n = x.len();
    let w = weights(sp, 0.);
    let mut trial = x.to_vec();
    let mut prev = f64::INFINITY;
    let mut count = 0;
    let mut lambda = 0.;
    while count < steps {
        ev.run::<true>(sp, mode, x);
        let m = ev.rows;
        let cost = norm2(&ev.r[..m]);
        if cost < 1e-60 || !cost.is_finite() || cost >= prev * (1. - 1e-12) {
            break;
        }
        prev = cost;
        let saved = ev.r[..m].to_vec();
        let mut ok = false;
        for _ in 0..4 {
            let cut = if cost < 1e-23 { 1e-23 } else { 1e-13 };
            let dx = qr(&ev.j[..m * n], &saved, n, &w, lambda, cut);
            let mag = max_abs(&dx);
            let mut scale = if mag > 0.5 { 0.5 / mag } else { 1. };
            for attempt in 0..7 {
                for k in 0..n {
                    trial[k] = x[k] + DD::of(scale) * dx[k];
                }
                ev.run::<false>(sp, mode, &trial);
                let mut next = norm2(&ev.r[..m]);
                // At a singular solution the step along a small singular
                // vector may be O(sqrt(r)). Project its quadratic defect
                // back onto the well-determined rows of the local model.
                if attempt == 0 && next >= cost && cost < 1e-20 && mag < 0.005 {
                    for _ in 0..3 {
                        let cor = qr(&ev.j[..m * n], &ev.r[..m], n, &w, 0., 1e-10);
                        if max_abs(&cor) > mag * 0.15 {
                            break;
                        }
                        axpy(&mut trial, DD::O, &cor);
                        ev.run::<false>(sp, mode, &trial);
                        let now = norm2(&ev.r[..m]);
                        if now >= next {
                            break;
                        }
                        next = now;
                        if next < 0.7 * cost {
                            break;
                        }
                    }
                }
                if next < cost {
                    x.copy_from_slice(&trial);
                    ok = true;
                    count += 1;
                    lambda = if next < cost * 0.1 { 0. } else { lambda * 0.35 };
                    break;
                }
                scale *= 0.5;
            }
            if ok {
                break;
            }
            lambda = if lambda == 0. {
                (cost.sqrt() * 0.1).max(1e-15)
            } else {
                lambda * 30.
            };
        }
        if !ok {
            // A direction tangent to a badly conditioned manifold can
            // decrease the distance to the root, while initially increasing
            // the residual by orders of magnitude. Try a short sequence of
            // full steps, committing it only if the residual actually falls.
            if cost < 1e-18 && count + 1 < steps {
                trial.copy_from_slice(x);
                for _ in 0..(steps - count).min(16) {
                    ev.run::<true>(sp, mode, &trial);
                    let dx = qr(&ev.j[..m * n], &ev.r[..m], n, &w, 0., 1e-21);
                    if max_abs(&dx) > 0.08 {
                        break;
                    }
                    axpy(&mut trial, DD::O, &dx);
                    count += 1;
                    ev.run::<false>(sp, mode, &trial);
                    if norm2(&ev.r[..m]) < cost {
                        x.copy_from_slice(&trial);
                        lambda = 0.;
                        ok = true;
                        break;
                    }
                }
            }
            if !ok || count >= steps {
                break;
            }
        }
    }
    ev.run::<false>(sp, mode, x);
    count
}
