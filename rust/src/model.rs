use crate::{counts::Site, Call};
use anyhow::{ensure, Result};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap};

type Hist = BTreeMap<(u32, u32), usize>;
fn token(sample: &str, chrom: &str, pos: usize, purpose: &str) -> u64 {
    let hash = blake2b_simd::Params::new()
        .hash_length(8)
        .hash(format!("{purpose}|20260803|{sample}|{chrom}|{pos}").as_bytes());
    u64::from_be_bytes(hash.as_bytes().try_into().unwrap())
}
fn bounds(c: &Call, n: u32) -> (u32, u32) {
    let low = c.allele_min.max(1. - c.allele_max);
    let high = c.allele_max.min(1. - c.allele_min);
    (
        c.min_allele_reads
            .max((low * n as f64 - 1e-12).ceil() as u32),
        (n - c.min_allele_reads).min((high * n as f64 + 1e-12).floor() as u32),
    )
}
fn logadd(a: f64, b: f64) -> f64 {
    let max = a.max(b);
    max + (-(a - b).abs()).exp().ln_1p()
}
fn component(n: u32, lo: u32, hi: u32, mean: f64, rho: f64) -> Vec<f64> {
    // The beta-binomial adjacent-mass ratio avoids cancellation of large log-gamma values.
    let scale = 1. / rho - 1.;
    let (alpha, beta) = (mean * scale, (1. - mean) * scale);
    let mut logs = Vec::with_capacity((hi - lo + 1) as usize);
    let mut value = 0.;
    logs.push(value);
    for k in lo..hi {
        value += (((n - k) as f64 / (k + 1) as f64)
            * ((k as f64 + alpha) / ((n - k - 1) as f64 + beta)))
            .ln();
        logs.push(value)
    }
    let largest = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let norm = largest + logs.iter().map(|p| (p - largest).exp()).sum::<f64>().ln();
    for x in &mut logs {
        *x -= norm
    }
    logs
}
fn groups(ed: &Hist) -> BTreeMap<u32, Vec<(u32, usize)>> {
    let mut out = BTreeMap::new();
    for (&(n, k), &w) in ed {
        out.entry(n).or_insert_with(Vec::new).push((k, w))
    }
    out
}
#[derive(Clone, Copy)]
struct Fit {
    p: u32,
    rho: f64,
    a: f64,
    ll: f64,
    bic: f64,
    iterations: usize,
}
impl Fit {
    fn json(self) -> Value {
        json!({"iterations":self.iterations,"ploidy":self.p,"rho":self.rho,"outer_fraction":if self.p==4{Some(self.a)}else{None},"log_likelihood":self.ll,"bic":self.bic,"converged":self.bic.is_finite()})
    }
}
fn objective(
    c: &Call,
    data: &BTreeMap<u32, Vec<(u32, usize)>>,
    p: u32,
    rho: f64,
    min_a: f64,
) -> (f64, f64) {
    let mut total = 0.;
    let mut terms = vec![];
    for (&n, rows) in data {
        let (lo, hi) = bounds(c, n);
        let center = if p != 3 {
            component(n, lo, hi, 0.5, rho)
        } else {
            vec![]
        };
        let side = if p != 2 {
            component(n, lo, hi, 1. / p as f64, rho)
        } else {
            vec![]
        };
        // Build the other component explicitly: asymmetric frequency bounds can round differently.
        let other = if p != 2 {
            component(n, lo, hi, 1. - 1. / p as f64, rho)
        } else {
            vec![]
        };
        for &(k, w) in rows {
            let i = (k - lo) as usize;
            let w = w as f64;
            if p == 2 {
                total += w * center[i];
                continue;
            }
            let outer = logadd(side[i], other[i]) - std::f64::consts::LN_2;
            if p == 3 {
                total += w * outer;
                continue;
            }
            let m = center[i].max(outer);
            let mid = (center[i] - m).exp();
            let difference = (outer - m).exp() - mid;
            terms.push((mid, difference, w));
            total += w * m;
        }
    }
    if p != 4 {
        return (total, 0.);
    }
    let slope = |a: f64| {
        terms
            .iter()
            .map(|&(m, d, w)| w * d / (m + a * d))
            .sum::<f64>()
    };
    let (mut l, mut h) = (min_a, 0.9999);
    let a = if slope(l) <= 0. {
        l
    } else if slope(h) >= 0. {
        h
    } else {
        for _ in 0..38 {
            let a = (l + h) / 2.;
            if slope(a) > 0. {
                l = a
            } else {
                h = a
            }
        }
        (l + h) / 2.
    };
    (
        total
            + terms
                .iter()
                .map(|&(m, d, w)| w * (m + a * d).ln())
                .sum::<f64>(),
        a,
    )
}
fn fit(c: &Call, h: &Hist, p: u32, min_a: f64) -> Fit {
    let data = groups(h);
    let size = h.values().sum::<usize>() as f64;
    let eval = |rho: f64| {
        let (ll, a) = objective(c, &data, p, rho, min_a);
        Fit {
            p,
            iterations: 0,
            rho,
            ll,
            a,
            bic: -2. * ll + if p == 4 { 2. } else { 1. } * size.ln(),
        }
    };
    let grid = [1e-5, 0.0001, 0.0005, 0.002, 0.01, 0.03, 0.08, 0.15, 0.25];
    let vals = grid.map(eval);
    let mut best = vals[0];
    for i in 0..vals.len() {
        if vals[i].ll > best.ll {
            best = vals[i]
        }
        if i > 0 && vals[i - 1].ll > vals[i].ll || i + 1 < vals.len() && vals[i + 1].ll > vals[i].ll
        {
            continue;
        }
        let (mut l, mut r) = (
            grid[i.saturating_sub(1)].ln(),
            grid[(i + 1).min(grid.len() - 1)].ln(),
        );
        let g = (5f64.sqrt() - 1.) / 2.;
        let mut a = eval((r - g * (r - l)).exp());
        let mut b = eval((l + g * (r - l)).exp());
        for _ in 0..34 {
            if a.ll > b.ll {
                r = b.rho.ln();
                b = a;
                a = eval((r - g * (r - l)).exp())
            } else {
                l = a.rho.ln();
                a = b;
                b = eval((l + g * (r - l)).exp())
            }
        }
        for mut f in [a, b] {
            f.iterations = 34;
            if f.ll > best.ll {
                best = f
            }
        }
    }
    best
}
fn ranking(c: &Call, h: &Hist) -> [Fit; 3] {
    let mut f = [2, 3, 4].map(|p| fit(c, h, p, 4. / 7.));
    f.sort_by(|a, b| a.bic.total_cmp(&b.bic));
    f
}
fn combine(h: &mut Hist, sub: &Hist, factor: usize) {
    for (k, n) in sub {
        *h.entry(*k).or_default() += n * factor
    }
}

// NumPy SeedSequence(20260803) initializes PCG64 to this state and stream.
// NumPy draws 32-bit bounded integers with Lemire's rejection method.
struct Pcg {
    state: u128,
    upper: Option<u32>,
}
impl Pcg {
    fn new() -> Self {
        Self {
            state: 55544916751566259812944087779332919189,
            upper: None,
        }
    }
    fn next(&mut self) -> u32 {
        if let Some(v) = self.upper.take() {
            return v;
        }
        self.state = self
            .state
            .wrapping_mul(47026247687942121848144207491837523525)
            .wrapping_add(166122690482121929491770933472435370785);
        let raw = ((self.state as u64) ^ (self.state >> 64) as u64)
            .rotate_right((self.state >> 122) as u32);
        self.upper = Some((raw >> 32) as u32);
        raw as u32
    }
    fn index(&mut self, n: u32) -> usize {
        if n == 1 {
            return 0;
        }
        let t = n.wrapping_neg() % n;
        loop {
            let v = self.next() as u64 * n as u64;
            if v as u32 >= t {
                return (v >> 32) as usize;
            }
        }
    }
}
fn profile(c: &Call, h: &Hist, fits: &[Fit]) -> Value {
    let lower = c.allele_min.min(1. - c.allele_max);
    let bins = ((0.5 - lower) / 0.005).ceil().max(1.) as usize;
    let index = |n: u32, k: u32| {
        ((((k.min(n - k) as f64 / n as f64) - lower) / 0.005) as usize).min(bins - 1)
    };
    let mut observed = vec![0.; bins];
    let mut depths = BTreeMap::new();
    let size = h.values().sum::<usize>() as f64;
    for (&(n, k), &w) in h {
        observed[index(n, k)] += w as f64 / size;
        *depths.entry(n).or_insert(0) += w
    }
    let mut models = BTreeMap::new();
    for f in fits {
        let mut freq = vec![0.; bins];
        let components = match f.p {
            2 => vec![(0.5, 1.)],
            3 => vec![(1. / 3., 0.5), (2. / 3., 0.5)],
            _ => vec![(0.25, f.a / 2.), (0.5, 1. - f.a), (0.75, f.a / 2.)],
        };
        for (&n, &w) in &depths {
            let (lo, hi) = bounds(c, n);
            for &(mean, mass) in &components {
                let probs = component(n, lo, hi, mean, f.rho);
                for (i, logp) in probs.into_iter().enumerate() {
                    freq[index(n, lo + i as u32)] += mass * logp.exp() * w as f64 / size
                }
            }
        }
        models.insert(f.p.to_string(), freq);
    }
    let mut edges: Vec<_> = (0..bins).map(|i| lower + i as f64 * 0.005).collect();
    edges.push(0.5);
    json!({"observed":observed,"fitted_models":models,"edges":edges,"sites":size as usize,"model":format!("{}x",fits[0].p)})
}
pub fn infer(c: &Call, names: &[String], sites: Vec<Site>, sample: &str) -> Result<Value> {
    let available = sites.len();
    let target = available.min(100000);
    let mut chromosomes = BTreeMap::new();
    for s in sites {
        chromosomes
            .entry(&names[s.tid])
            .or_insert_with(Vec::new)
            .push(s)
    }
    let mut quotas: BTreeMap<_, _> = chromosomes
        .iter()
        .map(|(&k, v)| (k, v.len() * target / available))
        .collect();
    let remaining = target - quotas.values().sum::<usize>();
    let mut rem: Vec<_> = chromosomes
        .iter()
        .map(|(&k, v)| (std::cmp::Reverse(v.len() * target % available), k))
        .collect();
    rem.sort();
    for (_, k) in rem.into_iter().take(remaining) {
        *quotas.get_mut(k).unwrap() += 1
    }
    let mut h = Hist::new();
    let mut blocks = BTreeMap::new();
    let mut chromosome_rows = vec![];
    let mut votes = [0usize; 5];
    for (chrom, mut sites) in chromosomes {
        let q = quotas[chrom];
        if q < sites.len() {
            let mut scored: Vec<_> = sites
                .into_iter()
                .map(|s| ((token(sample, chrom, s.pos, "site-sample"), s.pos), s))
                .collect();
            scored.select_nth_unstable_by_key(q, |x| x.0);
            sites = scored.into_iter().take(q).map(|(_, s)| s).collect();
        }
        let mut local = Hist::new();
        for s in sites {
            let n = s.major + s.minor;
            let k = if token(sample, chrom, s.pos, "allele-choice") & 1 == 0 {
                s.major
            } else {
                s.minor
            };
            let block = (s.pos - 1) / 5_000_000;
            let name = format!(
                "{chrom}:{}-{}",
                block * 5_000_000 + 1,
                (block + 1) * 5_000_000
            );
            *blocks
                .entry(name)
                .or_insert_with(Hist::new)
                .entry((n, k))
                .or_default() += 1;
            *local.entry((n, k)).or_default() += 1
        }
        combine(&mut h, &local, 1);
        if q < 200 {
            chromosome_rows.push(json!({"chrom":chrom,"sites":q,"status":"TOO_FEW_SITES"}));
            continue;
        }
        let f = ranking(c, &local);
        let delta = f[1].bic - f[0].bic;
        let pass = delta >= 10.;
        if pass {
            votes[f[0].p as usize] += 1
        }
        let mut row = json!({"chrom":chrom,"sites":q,"best_ploidy":f[0].p,"delta_bic":delta,"status":if pass{"PASS"}else{"LOW_DELTA_BIC"}});
        for fit in f {
            row[format!("bic_{}x", fit.p)] = json!(fit.bic)
        }
        chromosome_rows.push(row);
    }
    let f = ranking(c, &h);
    ensure!(f.iter().all(|x| x.bic.is_finite()), "non-finite model fit");
    let best = f[0];
    let delta = f[1].bic - best.bic;
    let relaxed = fit(c, &h, 4, 0.5001);
    let sensitive = f
        .iter()
        .filter(|x| x.p != 4)
        .copied()
        .chain([relaxed])
        .min_by(|a, b| a.bic.total_cmp(&b.bic))
        .unwrap()
        .p;
    let bs: Vec<_> = blocks.values().collect();
    let mut rng = Pcg::new();
    let mut draws = vec![];
    for _ in 0..100 {
        let mut multiplicities = BTreeMap::new();
        for _ in 0..bs.len() {
            *multiplicities
                .entry(rng.index(bs.len() as u32))
                .or_insert(0) += 1
        }
        draws.push(multiplicities.into_iter().collect::<Vec<(usize, usize)>>())
    }
    let mut unique = draws.clone();
    unique.sort();
    unique.dedup();
    let boot: HashMap<_, _> = unique
        .into_par_iter()
        .map(|key| {
            let mut h = Hist::new();
            for &(i, n) in &key {
                combine(&mut h, bs[i], n)
            }
            let ranks = ranking(c, &h);
            (key, (ranks, h.values().sum::<usize>()))
        })
        .collect();
    let mut bv = [0; 5];
    let mut bootstrap = vec![];
    for (i, key) in draws.iter().enumerate() {
        let (ranks, size) = &boot[key];
        let ok = ranks.iter().all(|f| f.bic.is_finite());
        if ok {
            bv[ranks[0].p as usize] += 1
        }
        let mut row = json!({"replicate":i+1,"status":if ok{"PASS"}else{"UNRESOLVED"},"sites":size,"best_ploidy":if ok{Some(ranks[0].p)}else{None}});
        for f in ranks {
            row[format!("bic_{}x", f.p)] = json!(f.bic)
        }
        bootstrap.push(row)
    }
    let informative = votes.iter().sum::<usize>();
    let agreement = votes[best.p as usize] as f64 / informative.max(1) as f64;
    let support = bv[best.p as usize] as f64 / 100.;
    let mut reasons = vec![];
    let mut warnings = vec![];
    if target < 25000 {
        reasons.push("LOW_SITE_COUNT")
    }
    if blocks.len() < 5 {
        warnings.push("TOO_FEW_BLOCKS")
    }
    if delta < 10. {
        reasons.push("LOW_DELTA_BIC")
    }
    if support < 0.85 {
        warnings.push("LOW_BOOTSTRAP_SUPPORT")
    }
    if best.rho <= 0.00001 + 0.01 * (0.25 - 0.00001) || best.rho >= 0.25 - 0.01 * (0.25 - 0.00001) {
        warnings.push("RHO_AT_BOUNDARY")
    }
    if best.p == 4 && best.a <= 4. / 7. + 0.01 * (1. - 4. / 7.) {
        warnings.push("A_AT_BOUNDARY")
    }
    if best.p == 4 && best.a >= 0.999 {
        warnings.push("A_AT_UPPER_BOUNDARY")
    }
    if sensitive != best.p {
        warnings.push("MODEL_ASSUMPTION_SENSITIVE")
    }
    if informative < 3 {
        warnings.push("INSUFFICIENT_CHROMOSOME_EVIDENCE")
    }
    if informative > 0 && agreement < 0.7 {
        warnings.push("CHROMOSOME_HETEROGENEITY")
    }
    let pred = if reasons.is_empty() {
        format!("{}x", best.p)
    } else {
        "UNCERTAIN".into()
    };
    let valid: i32 = bv.iter().sum();
    let evidence = json!({"sample":sample,"predicted_ploidy":pred,"best_hypothesis":format!("{}x",best.p),"best_model":if best.p==4{"M4P".into()}else{format!("M{}",best.p)},"delta_bic":delta,"selected_sites":target,"available_sites":available,"blocks":blocks.len(),"informative_chromosomes":informative,"chromosome_agreement":agreement,"bootstrap_support":support,"bootstrap_planned":100,"bootstrap_valid":valid,"bootstrap_unresolved":100-valid,"sensitivity_best_hypothesis":format!("{sensitive}x"),"qc_status":if !reasons.is_empty(){"FAIL"}else if warnings.is_empty(){"PASS"}else{"WARNING"},"uncertainty_reasons":if reasons.is_empty(){"NONE".into()}else{reasons.join(";")},"warnings":if warnings.is_empty(){"NONE".into()}else{warnings.join(";")}});
    let fits: BTreeMap<_, _> = f.iter().map(|f| (f.p.to_string(), f.json())).collect();
    let block_rows: Vec<_> = blocks
        .iter()
        .map(|(name, h)| json!({"block":name,"chrom":name.rsplit_once(':').unwrap().0,"selected_sites":h.values().sum::<usize>()}))
        .collect();
    Ok(
        json!({"result":evidence,"fits":fits,"sensitivity_4x_fit":relaxed.json(),"frequency_profile":profile(c,&h,&f),"chromosomes":chromosome_rows,"blocks":block_rows,"bootstrap":bootstrap,"bootstrap_votes":{"2x":bv[2],"3x":bv[3],"4x":bv[4]},"chromosome_votes":{"2x":votes[2],"3x":votes[3],"4x":votes[4]}}),
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn numpy_bootstrap_stream() {
        let mut r = Pcg::new();
        assert_eq!(
            (0..12).map(|_| r.index(3)).collect::<Vec<_>>(),
            [2, 2, 1, 1, 0, 1, 1, 0, 1, 1, 1, 2]
        );
    }
}
