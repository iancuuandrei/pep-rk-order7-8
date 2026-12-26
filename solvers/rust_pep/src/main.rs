mod eval;
mod lm;
mod num;
mod search;
mod shape;
mod spec;
mod stability;
#[cfg(test)]
mod tests;
use eval::{Eval, off};
use num::{DD, Real};
use rand::{Rng, SeedableRng, rngs::SmallRng};
use serde_json::{Value, json};
use spec::{Mode, Spec};
use std::fs;
use std::path::{Path, PathBuf};

fn input(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap_or_else(|e| panic!("{} {e}", path.display())))
        .unwrap()
}
fn arg(name: &str, default: &str) -> String {
    std::env::args()
        .skip_while(|v| v != name)
        .nth(1)
        .unwrap_or_else(|| default.into())
}
fn flag(name: &str) -> bool {
    std::env::args().any(|v| v == name)
}
fn usize_arg(name: &str, default: usize) -> usize {
    arg(name, &default.to_string()).parse().unwrap()
}
fn pack(v: &Value) -> Vec<DD> {
    let parse = |z: &Value| {
        if let Some(s) = z.as_str() {
            DD::parse(s)
        } else {
            DD::of(z.as_f64().unwrap())
        }
    };
    let mut x = vec![];
    let b = v["b"].as_array().unwrap();
    for i in 1..b.len() {
        for j in 0..i {
            x.push(parse(&v["A"][i][j]));
        }
    }
    x.extend(b.iter().map(parse));
    x
}
fn dump(s: usize, sp: &Spec<DD>, mode: Mode) {
    let f = sp.f64();
    let mut rng = SmallRng::seed_from_u64(usize_arg("--seed", 1847) as u64);
    let x = if flag("--input") {
        pack(&input(Path::new(&arg("--input", ""))))
    } else {
        (0..off(s) + s)
            .map(|_| DD::of(rng.random_range(-0.2..0.45)))
            .collect()
    };
    let xf = x.iter().map(|z| z.hi()).collect::<Vec<_>>();
    let mut ef = Eval::new(s, &f);
    let mut ed = Eval::new(s, sp);
    ef.run::<true>(&f, mode, &xf);
    ed.run::<true>(sp, mode, &x);
    let m = ef.rows;
    let n = ef.n;
    let err = |v: &[f64], w: &[DD]| {
        v.iter()
            .zip(w)
            .map(|(a, b)| (a - b.hi()).abs())
            .fold(0., f64::max)
    };
    let delta_r = err(&ef.r, &ed.r);
    let delta_j = err(&ef.j, &ed.j);
    println!(
        "{}",
        json!({"x":xf,"r":&ef.r[..m],"j":&ef.j[..m*n],"m":m,"n":n,"base":sp.eq.len(),"delta_r":delta_r,"delta_j":delta_j,
        "rdd":ed.r[..m].iter().map(|z|z.decimal()).collect::<Vec<_>>()})
    );
}
fn main() {
    if flag("--help") || flag("-h") {
        println!(
            "{}",
            r#"Rust PEP search, compiled for the local CPU

  rust_pep --s 8 --p 4 --q 7 --mode c2d1 --starts 64 --iters 1200
  rust_pep --suite --starts 36 --iters 1000 --reg 1e-4 --threads 16
  rust_pep --s 6 --p 3 --q 6 --input logs/cal_6.json --starts 1 --polish-only --polish 90

Targets  --s N --p N --q N | --targets 8/4/7,11/4/8 | --suite
Modes    --mode free,c2,d1,c2d1,c3d1,sym | all
Search   --starts N --iters N --threads N --seed N --run UNIQUE_NAME
         --reg LAMBDA --imag STRENGTH --scale EXPONENT --correct N
         --cap MAX_ABS --full --shape 0|1|2|3
Seeds    --input TABLEAU.json | --parents PATHS.lst [--jitter AMPLITUDE]
Polish   --polish N --polish-only
Radius   --radius I_PER_STAGE [--radius-step STEP --radius-count N]
Debug    --dump [--reduced] [--input TABLEAU.json]

One completed start contributes one final candidate. All below 1e-8 plus
the minimum for each group are written into results/raw/rust_pep. See
README.md for the auxiliary equations and result interpretation."#
        );
        return;
    }
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let table = input(&root.join("referee/tables_order8.json"));
    let s = usize_arg("--s", 8);
    let p = usize_arg("--p", 4);
    let q = usize_arg("--q", 7);
    assert!((2..=32).contains(&s));
    if flag("--dump") {
        return dump(
            s,
            &Spec::build(&table, p, q, flag("--reduced")),
            Mode::parse(&arg("--mode", "free")),
        );
    }
    search::run(&root, &table, s, p, q);
}
