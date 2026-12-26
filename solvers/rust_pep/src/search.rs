use crate::eval::{Eval, off};
use crate::lm::{Params, max_abs, minimize, norm2, polish};
use crate::num::{DD, Real};
use crate::spec::{Mode, Spec};
use crate::stability::stability;
use crate::{arg, flag, input, pack, usize_arg};
use rand::{Rng, SeedableRng, rngs::SmallRng};
use rayon::prelude::*;
use serde_json::{Value, json};
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

struct Target {
    s: usize,
    sp: Spec<DD>,
    fast: Spec<f64>,
}
#[derive(Clone)]
struct Candidate {
    x: Vec<DD>,
    err: f64,
    l2: f64,
    constraint: f64,
    d: f64,
    power: usize,
    stab: f64,
    coeff: f64,
    index: usize,
    seed: u64,
    dd_steps: usize,
    dd_sec: f64,
    phase1: f64,
    pre: f64,
    scale: f64,
    reg: f64,
}
impl Candidate {
    fn save(&self, t: &Target, mode: Mode, output: &Path, run: &str) -> PathBuf {
        let s = t.s;
        let p = t.sp.p;
        let q = t.sp.q;
        let h = off(s);
        let mode = mode.name();
        let kind = if self.err < 1e-8 { "hit" } else { "near" };
        let filename = output.join(format!(
            "{run}_{s}_{p}_{q}_{mode}_{:06}_{kind}.json",
            self.index
        ));
        let a = (0..s)
            .map(|i| {
                (0..s)
                    .map(|j| {
                        if j < i {
                            self.x[off(i) + j].decimal()
                        } else {
                            "0".into()
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let b = self.x[h..].iter().map(|z| z.decimal()).collect::<Vec<_>>();
        let data = json!({"s":s,"p":p,"q":q,"strategy":format!("rust_pep/{run}/{mode}"),"mode":mode,
            "res_max":self.err,"res_l2":self.l2,"max_coeff":self.coeff,"I_stab_per_s":self.stab,"A":a,"b":b,
            "structural_max":self.constraint,"leading_imag_coeff":self.d,"leading_imag_power":self.power,
            "start":self.index,"rng_seed":self.seed,"f64_pre_polish":self.pre,"dd_steps":self.dd_steps,
            "dd_ms":self.dd_sec*1000.,"phase1_objective":self.phase1,"scale":self.scale,"reg":self.reg});
        let tmp = filename.with_extension("tmp");
        fs::write(&tmp, serde_json::to_vec_pretty(&data).unwrap()).unwrap();
        fs::rename(tmp, &filename).unwrap();
        filename
    }
}
#[derive(Default)]
struct Stats {
    best: Option<Candidate>,
    hits: usize,
    strict: usize,
    best_stab: f64,
    starts: usize,
    jac: usize,
    evals: usize,
    de: usize,
    dj: usize,
    seconds: f64,
}
struct Options {
    parents: Vec<Vec<DD>>,
    radius: f64,
    radius_step: f64,
    radius_count: usize,
    shape: usize,
    steps: usize,
    polish: usize,
    seed: u64,
    reg: f64,
    scale: f64,
    imag: f64,
    cap: f64,
    corrections: usize,
    init: Option<Vec<DD>>,
    jitter: f64,
    polish_only: bool,
}
fn number(name: &str, default: f64) -> f64 {
    arg(name, &default.to_string()).parse().unwrap()
}
fn initialize(s: usize, k: usize, mode: Mode, rng: &mut SmallRng) -> Vec<f64> {
    let h = off(s);
    let mut x = vec![0.; h + s];
    let mut c = vec![0.; s];
    let spread = [0.1, 0.3, 0.55, 0.9, 0.23, 0.12, 0.6, 0.45][k % 8];
    let r = |rng: &mut SmallRng| rng.random_range(-1.0..1.0);
    for i in 1..s {
        let u = i as f64 / (s - 1) as f64;
        c[i] = match k % 5 {
            0 => u,
            1 => 0.5 + 0.6 * r(rng),
            2 => u + 0.2 * r(rng),
            3 => 0.5 - 0.5 * (u * std::f64::consts::PI).cos(),
            _ => 0.5 + 0.48 * r(rng),
        };
    }
    if k % 4 != 3 || mode.d1() {
        c[s - 1] = 1.;
    }
    if mode.c2() {
        c[1] = 0.1 + 0.45 * rng.random::<f64>();
    }
    if mode == Mode::C3D1 && s >= 3 {
        c[2] = 1.5 * c[1];
    }
    if mode == Mode::Sym {
        for i in 0..=s / 2 {
            let j = s - 1 - i;
            if i <= j {
                c[j] = if i == j { 0.5 } else { 1. - c[i] }
            }
        }
    }
    for i in 1..s {
        let row = &mut x[off(i)..off(i + 1)];
        for v in row.iter_mut() {
            *v = spread * r(rng);
        }
        let delta = (c[i] - row.iter().sum::<f64>()) / i as f64;
        for v in row.iter_mut() {
            *v += delta;
        }
        if (mode.c2() || k % 7 == 6) && i >= 2 {
            let mean = c[..i].iter().sum::<f64>() / i as f64;
            let denom = c[..i].iter().map(|v| (v - mean).powi(2)).sum::<f64>();
            let defect = c[i] * c[i] * 0.5 - row.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>();
            if denom > 1e-4 && (defect / denom.sqrt()).abs() < 2.5 {
                for j in 0..i {
                    row[j] += defect * (c[j] - mean) / denom;
                }
            }
        }
    }
    let b = &mut x[h..];
    for i in 0..s {
        b[i] = if mode == Mode::Sym && s - 1 - i < i {
            b[s - 1 - i]
        } else {
            0.4 * spread * r(rng)
        };
    }
    let delta = (1. - b.iter().sum::<f64>()) / s as f64;
    for z in b.iter_mut() {
        *z += delta;
    }
    if mode.c2() {
        b[0] += b[1];
        b[1] = 0.;
    }
    x
}
struct Finished {
    c: Candidate,
    jac: usize,
    evals: usize,
    de: usize,
    dj: usize,
    sec: f64,
}
// Inherit a tableau, optionally removing one internal stage. Fold its
// outgoing coefficients into the nearest available earlier node. The
// inherited tableau is just a starting point for the complete optimization.
fn inherit(source: &[DD], s: usize, k: usize) -> Vec<f64> {
    let n = off(s) + s;
    if source.len() == n {
        return source.iter().map(|z| z.hi()).collect();
    }
    let m = s + 1;
    assert_eq!(source.len(), off(m) + m, "expected s or s+1 stages");
    let drop = s - 1 - k % (s - 1);
    let node = |i: usize| {
        source[off(i)..off(i + 1)]
            .iter()
            .map(|z| z.hi())
            .sum::<f64>()
    };
    let nearest = (0..drop)
        .min_by(|&i, &j| {
            (node(i) - node(drop))
                .abs()
                .total_cmp(&(node(j) - node(drop)).abs())
        })
        .unwrap();
    let mut x = Vec::with_capacity(n);
    for i in 1..=m {
        if i == drop {
            continue;
        }
        for j in 0..i {
            if j == drop {
                continue;
            }
            let mut a = source[off(i) + j].hi();
            if j == nearest && i > drop {
                a += source[off(i) + drop].hi();
            }
            x.push(a);
        }
    }
    x
}
fn start(t: &Target, mode: Mode, k: usize, opt: &Options) -> Finished {
    let begin = Instant::now();
    let sp = &t.sp;
    let fast = &t.fast;
    let s = t.s;
    let seed = opt.seed.wrapping_add(
        k as u64 * 1000003 + (s * 1000 + sp.p * 100 + sp.q * 10 + mode as usize) as u64,
    );
    let mut rng = SmallRng::seed_from_u64(seed);
    let mut x = if !opt.parents.is_empty() {
        inherit(
            &opt.parents[k % opt.parents.len()],
            s,
            k / opt.parents.len(),
        )
    } else if let Some(source) = &opt.init {
        inherit(source, s, k)
    } else {
        initialize(s, k, mode, &mut rng)
    };
    if opt.jitter > 0. {
        for z in &mut x {
            *z += opt.jitter * rng.random_range(-1.0..1.0);
        }
    }
    let mut ev = Eval::new(s, fast);
    let scale = if opt.scale < 0. {
        [0.5, 0.25, 0.75, 0., 0.4, 0.8, 0.3][k % 7]
    } else {
        opt.scale
    };
    let mut par = Params {
        radius: opt.radius
            + opt.radius_step * ((k / opt.parents.len().max(1)) % opt.radius_count) as f64,
        shape: opt.shape,
        steps: opt.steps,
        scale,
        reg: opt.reg,
        imag: opt.imag,
        mu: -1e-4,
        corrections: opt.corrections,
        cap: opt.cap,
    };
    let mut phase1 = 0.;
    if !opt.polish_only {
        if par.reg > 0. || par.imag > 0. {
            par.steps = (opt.steps / 4).max(1);
            phase1 = minimize(&mut ev, fast, mode, &mut x, par);
            par.reg = 0.;
            par.imag = 0.;
            par.mu = -1e-8;
            par.steps = opt.steps.saturating_sub(par.steps);
        }
        minimize(&mut ev, fast, mode, &mut x, par);
    }
    let mut xd = if opt.polish_only && opt.jitter == 0. {
        let src = if !opt.parents.is_empty() {
            &opt.parents[k % opt.parents.len()]
        } else {
            opt.init.as_ref().unwrap()
        };
        assert_eq!(src.len(), x.len(), "polish-only cannot drop a stage");
        src.clone()
    } else {
        x.iter().map(|&v| DD::of(v)).collect::<Vec<_>>()
    };
    let mut ed = Eval::new(s, sp);
    ed.run::<false>(sp, mode, &xd);
    let m = sp.eq.len();
    let pre = max_abs(&ed.r[..m]);
    let tick = Instant::now();
    let dd_steps = if pre < 1e-6 || opt.polish_only {
        let before = xd.clone();
        let it = polish(&mut ed, sp, mode, &mut xd, opt.polish);
        if max_abs(&ed.r[..m]) > pre {
            xd = before;
            ed.run::<false>(sp, mode, &xd);
        }
        it
    } else {
        0
    };
    let dd_sec = tick.elapsed().as_secs_f64();
    let err = max_abs(&ed.r[..m]);
    let l2 = norm2(&ed.r[..m]).sqrt();
    let constraint = max_abs(&ed.r[m..ed.rows]);
    let (stab, d, power) = stability(s, &xd);
    let coeff = max_abs(&xd);
    let c = Candidate {
        x: xd,
        err,
        l2,
        constraint,
        d,
        power,
        stab,
        coeff,
        index: k,
        seed,
        dd_steps,
        dd_sec,
        phase1,
        pre,
        scale,
        reg: opt.reg,
    };
    Finished {
        c,
        jac: ev.jac_calls,
        evals: ev.calls,
        de: ed.calls,
        dj: ed.jac_calls,
        sec: begin.elapsed().as_secs_f64(),
    }
}
pub fn run(root: &Path, table: &Value, s: usize, p: usize, q: usize) {
    let targets = if flag("--suite") {
        vec![
            (8, 4, 7),
            (8, 3, 7),
            (9, 4, 7),
            (9, 5, 7),
            (7, 3, 7),
            (7, 4, 7),
            (10, 4, 8),
            (11, 4, 8),
            (12, 4, 8),
            (10, 5, 8),
            (9, 4, 8),
        ]
    } else if flag("--targets") {
        arg("--targets", "")
            .split(',')
            .map(|v| {
                let a = v
                    .split('/')
                    .map(|v| v.parse::<usize>().unwrap())
                    .collect::<Vec<_>>();
                (a[0], a[1], a[2])
            })
            .collect()
    } else {
        vec![(s, p, q)]
    };
    let names = arg("--mode", if flag("--suite") { "all" } else { "free" });
    let modes = (if names == "all" {
        "free,c2,d1,c2d1,c3d1,sym"
    } else {
        &names
    })
    .split(',')
    .map(Mode::parse)
    .collect::<Vec<_>>();
    let parents = if flag("--parents") {
        fs::read_to_string(arg("--parents", ""))
            .unwrap()
            .lines()
            .map(str::trim)
            .filter(|v| !v.is_empty())
            .map(|v| pack(&input(Path::new(v))))
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    if flag("--parents") {
        assert!(!parents.is_empty());
    }
    let starts = usize_arg(
        "--starts",
        if parents.is_empty() {
            16
        } else {
            parents.len()
        },
    );
    let threads = usize_arg("--threads", 16);
    let run = arg(
        "--run",
        &format!(
            "run{}",
            std::time::UNIX_EPOCH.elapsed().unwrap().as_millis()
        ),
    );
    assert!(
        run.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
    );
    let opt = Options {
        parents,
        radius: number("--radius", 0.),
        radius_step: number("--radius-step", 0.),
        radius_count: usize_arg("--radius-count", 1).max(1),
        shape: usize_arg("--shape", 0),
        steps: usize_arg("--iters", 800),
        polish: usize_arg("--polish", 12),
        seed: usize_arg("--seed", 7491) as u64,
        reg: number("--reg", 0.),
        scale: number("--scale", -1.),
        imag: number("--imag", 0.),
        cap: number("--cap", 40.),
        corrections: usize_arg("--correct", 2),
        init: flag("--input").then(|| pack(&input(Path::new(&arg("--input", ""))))),
        jitter: number("--jitter", 0.),
        polish_only: flag("--polish-only"),
    };
    assert!(starts > 0 && threads > 0);
    if opt.shape > 0 {
        assert!(targets.iter().all(|&(s, _, _)| s >= 4));
    }
    if opt.polish_only {
        assert!(opt.init.is_some() || !opt.parents.is_empty());
    }
    let output = root
        .join("results/raw/rust_pep")
        .canonicalize()
        .unwrap_or_else(|_| root.join("results/raw/rust_pep"));
    fs::create_dir_all(&output).unwrap();
    let logs = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("logs");
    fs::create_dir_all(&logs).unwrap();
    let file = Mutex::new(
        File::create_new(logs.join(format!("{run}.jsonl"))).expect("Pass a unique --run name"),
    );
    let data = targets
        .into_iter()
        .map(|(s, p, q)| {
            assert!((2..=32).contains(&s));
            let sp = Spec::build(table, p, q, false);
            let fast = Spec::build(table, p, q, !flag("--full")).f64();
            Target { s, sp, fast }
        })
        .collect::<Vec<_>>();
    let groups = data.len() * modes.len();
    let stats = (0..groups)
        .map(|_| Mutex::new(Stats::default()))
        .collect::<Vec<_>>();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(4 * 1024 * 1024)
        .build()
        .unwrap();
    let start_time = Instant::now();
    println!(
        "{run} {threads} threads, {groups} groups, {} starts/group, {} iters",
        starts, opt.steps
    );
    pool.install(|| (0..starts*groups).into_par_iter().for_each(|id|{
        let k=id/groups;
        let g=id%groups;
        let t=&data[g/modes.len()]; let mode=modes[g%modes.len()];
        let done=start(t,mode,k,&opt);
        let mut st=stats[g].lock().unwrap();
        let c=done.c;
        let is_best=st.best.as_ref().is_none_or(|b|c.err<b.err);
        if is_best {st.best=Some(c.clone());}
        let mut path=None;
        if c.err<1e-8 {
            st.hits+=1;if c.err<1e-25 {st.strict+=1;st.best_stab=st.best_stab.max(c.stab);}
            path=Some(c.save(t,mode,&output,&run));
        }
        st.jac+=done.jac;st.evals+=done.evals;st.de+=done.de;st.dj+=done.dj;st.seconds+=done.sec;st.starts+=1;
        if st.starts==starts {
            let b=st.best.as_ref().unwrap();
            let saved=b.save(t,mode,&output,&run);
            println!("{:2} {} {} {:5} max {:.5e} |X| {:.6} I/s {:.8} structural {:.3e} hits {}/{} strict {} top I/s {:.8} best {}",
                t.s,t.sp.p,t.sp.q,mode.name(),b.err,b.coeff,b.stab,b.constraint,st.hits,st.starts,st.strict,st.best_stab,saved.file_name().unwrap().to_string_lossy());
            if is_best {path=Some(saved);}
        }
        let line=json!({"s":t.s,"p":t.sp.p,"q":t.sp.q,"mode":mode.name(),"k":k,"seed":c.seed,"scale":c.scale,"err":c.err,"pre":c.pre,"l2":c.l2,
            "constraint":c.constraint,"stab":c.stab,"coeff":c.coeff,"dd_steps":c.dd_steps,"dd_ms":1000.*c.dd_sec,"jac":done.jac,
            "evals":done.evals,"dd_evals":done.de,"dd_jac":done.dj,"secs":done.sec,"path":path});
        writeln!(file.lock().unwrap(),"{line}").unwrap();
    }));
    let sec = start_time.elapsed().as_secs_f64();
    let (mut evals, mut jac, mut dd, mut dj, mut strict, mut hits) = (0, 0, 0, 0, 0, 0);
    for m in stats {
        let st = m.into_inner().unwrap();
        evals += st.evals;
        jac += st.jac;
        dd += st.de;
        dj += st.dj;
        strict += st.strict;
        hits += st.hits;
    }
    let summary = json!({"run":run,"seconds":sec,"threads":threads,"starts":starts*groups,"evals":evals,"jac":jac,
        "dd_evals":dd,"dd_jac":dj,"hits":hits,"strict":strict,"evals_per_sec":evals as f64/sec,"jac_per_sec":jac as f64/sec,
        "args":std::env::args().skip(1).collect::<Vec<_>>()});
    println!("{summary}");
    fs::write(
        logs.join(format!("{run}.summary.json")),
        serde_json::to_vec_pretty(&summary).unwrap(),
    )
    .unwrap();
}
