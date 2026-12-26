use crate::num::{DD, Real};
use serde_json::Value;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, PartialOrd, Ord)]
pub enum Mode {
    Free,
    C2,
    D1,
    C2D1,
    C3D1,
    Sym,
}
impl Mode {
    pub fn parse(name: &str) -> Self {
        match name {
            "free" => Self::Free,
            "c2" => Self::C2,
            "d1" => Self::D1,
            "c2d1" => Self::C2D1,
            "c3d1" => Self::C3D1,
            "sym" => Self::Sym,
            _ => panic!("invalid mode {name}"),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Free => "free",
            Self::C2 => "c2",
            Self::D1 => "d1",
            Self::C2D1 => "c2d1",
            Self::C3D1 => "c3d1",
            Self::Sym => "sym",
        }
    }
    pub fn c2(self) -> bool {
        matches!(self, Self::C2 | Self::C2D1 | Self::C3D1)
    }
    pub fn d1(self) -> bool {
        matches!(self, Self::D1 | Self::C2D1 | Self::C3D1)
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Tree {
    One,
    Apply(usize),
    Product(usize, usize),
}
#[derive(Clone)]
pub enum Op<T> {
    Product(usize, usize),
    Linear(Vec<(usize, T)>),
}
#[derive(Clone)]
pub struct Eqn<T> {
    pub terms: Vec<(usize, T)>,
    pub offset: T,
    pub order: usize,
}
#[derive(Clone)]
pub struct Spec<T> {
    pub trees: Vec<Tree>,
    pub ops: Vec<Op<T>>,
    pub eq: Vec<Eqn<T>>,
    pub chains: Vec<usize>,
    pub p: usize,
    pub q: usize,
    pub reduced: bool,
}
fn int(x: &Value) -> usize {
    x.as_u64().unwrap() as usize
}
fn arr(x: &Value) -> &[Value] {
    x.as_array().unwrap()
}

impl Spec<DD> {
    pub fn build(table: &Value, p: usize, q: usize, reduced: bool) -> Self {
        assert!((1..=8).contains(&p) && p <= q && q <= 8);
        let reduced = reduced && q < 2 * (p + 1);
        let t = arr(&table["trees"]);
        let nt = t.iter().take_while(|z| int(&z["order"]) <= q).count();
        let nc = t.iter().take_while(|z| int(&z["order"]) <= p).count();
        let mut trees = Vec::new();
        let mut idx = BTreeMap::new();
        let mut chains = vec![0, 0];
        for (i, z) in t.iter().take(nt).enumerate() {
            assert_eq!(int(&z["idx"]), i);
            let mut k = arr(&z["children"]).iter().map(int).collect::<Vec<_>>();
            k.sort_unstable();
            let tree = match k.len() {
                0 => Tree::One,
                1 => {
                    if chains.last() == Some(&k[0]) {
                        chains.push(i);
                    }
                    Tree::Apply(k[0])
                }
                _ => Tree::Product(idx[&vec![k[0]]], idx[&k[1..]]),
            };
            idx.insert(k, i);
            trees.push(tree);
        }
        let mut ops = vec![];
        let mut vs = vec![0usize; nt];
        let mut cache = BTreeMap::new();
        // On the classical constraint set v[0] = 1, all other orders <= p
        // vanish. If q < 2*(p+1), modified terms then contain at most one
        // surviving higher-order factor. This is an optional zero-set-equivalent
        // preconditioner ONLY for search. Always report with the full map.
        let mut lift = vec![vec![DD::Z; nt + 1]; nt];
        if reduced {
            lift[0][nt] = DD::O;
            for i in nc..nt {
                lift[i][i] = DD::O;
                'term: for term in arr(&table["mod_eq_terms"][i]) {
                    let c = DD::of(term["num"].as_f64().unwrap())
                        / DD::of(term["den"].as_f64().unwrap());
                    let mut high = 0;
                    for f in arr(&term["factors"]) {
                        let j = int(&f[0]);
                        if j == 0 {
                            continue;
                        }
                        if j < nc {
                            continue 'term;
                        }
                        assert_eq!(high, 0);
                        assert_eq!(int(&f[1]), 1);
                        high = j;
                    }
                    for j in nc..=nt {
                        lift[i][j] = lift[i][j] - c * lift[high][j];
                    }
                }
            }
        } else {
            for i in 1..nt {
                let mut terms = vec![(i, DD::O)];
                for term in arr(&table["mod_eq_terms"][i]) {
                    let c = DD::of(term["num"].as_f64().unwrap())
                        / DD::of(term["den"].as_f64().unwrap());
                    let mut a = None;
                    for f in arr(&term["factors"]) {
                        let j = vs[int(&f[0])];
                        for _ in 0..int(&f[1]) {
                            a = Some(match a {
                                None => j,
                                Some(k) => *cache.entry((k, j)).or_insert_with(|| {
                                    let v = nt + ops.len();
                                    ops.push(Op::Product(k, j));
                                    v
                                }),
                            });
                        }
                    }
                    terms.push((a.unwrap(), -c));
                }
                vs[i] = nt + ops.len();
                ops.push(Op::Linear(terms));
            }
        }
        let mut eq = vec![];
        for r in 1..=p {
            for ti in arr(&table["order_slices"][r.to_string()]) {
                let i = int(ti);
                eq.push(Eqn {
                    terms: vec![(i, DD::O)],
                    offset: -DD::O / DD::of(t[i]["gamma"].as_f64().unwrap()),
                    order: r,
                });
            }
        }
        for r in p + 1..=q {
            for row in arr(&table["ep_by_order"][r.to_string()]["annihilator_sparse"]) {
                let sp = arr(&row["w_sparse"]);
                let norm = DD::of(sp.iter().map(|z| z[1].as_f64().unwrap().powi(2)).sum()).sqrt();
                let mut terms = vec![];
                let mut offset = DD::Z;
                let mut coeff = vec![DD::Z; nt + 1];
                for z in sp {
                    let i = int(&z[0]);
                    let w = DD::of(z[1].as_f64().unwrap())
                        / DD::of(t[i]["sigma"].as_f64().unwrap())
                        / norm;
                    if reduced {
                        for j in nc..=nt {
                            coeff[j] = coeff[j] + w * lift[i][j];
                        }
                    } else {
                        terms.push((vs[i], w));
                    }
                }
                if reduced {
                    offset = coeff[nt];
                    for (j, &c) in coeff[..nt].iter().enumerate() {
                        if c.hi().abs() > 1e-28 {
                            terms.push((j, c));
                        }
                    }
                }
                eq.push(Eqn {
                    terms,
                    offset,
                    order: r,
                });
            }
        }
        Self {
            trees,
            ops,
            eq,
            chains,
            p,
            q,
            reduced,
        }
    }
    pub fn f64(&self) -> Spec<f64> {
        let map = |a: &[(usize, DD)]| a.iter().map(|&(i, c)| (i, c.hi())).collect();
        Spec {
            trees: self.trees.clone(),
            chains: self.chains.clone(),
            ops: self
                .ops
                .iter()
                .map(|op| match op {
                    Op::Product(a, b) => Op::Product(*a, *b),
                    Op::Linear(v) => Op::Linear(map(v)),
                })
                .collect(),
            eq: self
                .eq
                .iter()
                .map(|r| Eqn {
                    terms: map(&r.terms),
                    offset: r.offset.hi(),
                    order: r.order,
                })
                .collect(),
            p: self.p,
            q: self.q,
            reduced: self.reduced,
        }
    }
}
