use crate::eval::{Eval, off};
use crate::input;
use crate::num::{DD, Real};
use crate::spec::{Mode, Spec};
use std::path::Path;
fn table() -> serde_json::Value {
    input(&Path::new(env!("CARGO_MANIFEST_DIR")).join("../../referee/tables_order8.json"))
}
#[test]
fn structural_and_search_derivatives() {
    let t = table();
    let sp = Spec::build(&t, 4, 8, true).f64();
    let s = 10;
    let n = off(s) + s;
    let x = (0..n)
        .map(|k| ((k as f64) * 4.751).sin() * 0.16 + 0.08)
        .collect::<Vec<_>>();
    let mut ev = Eval::new(s, &sp);
    for mode in [
        Mode::Free,
        Mode::C2,
        Mode::D1,
        Mode::C2D1,
        Mode::C3D1,
        Mode::Sym,
    ] {
        ev.run::<true>(&sp, mode, &x);
        ev.shape::<true>(8, &x, 3);
        ev.imag_point::<true>(8, &x, 1., 2., 0., true);
        let jac = ev.j.clone();
        let m = ev.rows;
        let mut delta = 0_f64;
        for k in 0..n {
            let h = 0.0004;
            let mut fd = vec![0.; m];
            for (step, scale) in [(2., -1.), (1., 8.), (-1., -8.), (-2., 1.)] {
                let mut y = x.clone();
                y[k] += step * h;
                ev.run::<false>(&sp, mode, &y);
                ev.shape::<false>(8, &y, 3);
                ev.imag_point::<false>(8, &y, 1., 2., 0., true);
                for i in 0..m {
                    fd[i] += scale * ev.r[i];
                }
            }
            for i in 0..m {
                delta = delta.max((jac[i * n + k] - fd[i] / (12. * h)).abs());
            }
        }
        println!("{} max absolute Jacobian error {:e}", mode.name(), delta);
        assert!(delta < 1e-10);
    }
}
#[test]
fn exact_and_reduced_have_same_zeros() {
    let t = table();
    let s = 4;
    let x = ["1/2", "0", "1/2", "0", "0", "1", "1/6", "1/3", "1/3", "1/6"].map(DD::parse);
    for reduced in [true, false] {
        let sp = Spec::build(&t, 3, 4, reduced);
        let mut ev = Eval::new(s, &sp);
        ev.run::<true>(&sp, Mode::Free, &x);
        assert!(ev.r[..ev.rows].iter().all(|w| w.hi().abs() < 1e-29));
    }
}
#[test]
fn counts() {
    let t = table();
    for (p, q, m) in [
        (2, 6, 21),
        (3, 6, 22),
        (3, 7, 41),
        (4, 7, 42),
        (5, 7, 47),
        (4, 8, 89),
        (5, 8, 94),
    ] {
        let sp = Spec::build(&t, p, q, false);
        assert_eq!(sp.eq.len(), m);
        assert_eq!(sp.trees.len(), [0, 1, 2, 4, 8, 17, 37, 85, 200][q]);
    }
}
