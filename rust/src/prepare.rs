use crate::{atomic, checksum, identity, json_file, lock_request, validate_assets, Prepare};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, HashMap, HashSet, VecDeque},
    fs,
    io::{BufRead, BufReader},
    path::Path,
};

type Span = (usize, usize);
type Bed = BTreeMap<String, Vec<Span>>;
struct Contig {
    name: String,
    seq: Vec<u8>,
    assembly_gaps: Vec<Span>,
}
fn base(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' | b'U' => 3,
        _ => 4,
    }
}
fn fasta(path: &Path) -> Result<Vec<Contig>> {
    let mut contigs: Vec<Contig> = vec![];
    let mut names = HashSet::new();
    for line in BufReader::new(fs::File::open(path)?).lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            let name = header
                .split_whitespace()
                .next()
                .context("empty FASTA name")?;
            ensure!(names.insert(name.to_owned()), "duplicate FASTA name {name}");
            contigs.push(Contig {
                name: name.into(),
                seq: vec![],
                assembly_gaps: vec![],
            });
        } else if !line.trim().is_empty() {
            let c = contigs.last_mut().context("missing FASTA header")?;
            for raw in line.trim().bytes() {
                let pos = c.seq.len();
                let raw = raw.to_ascii_uppercase();
                // SeqAn maps U to T during matching. The MapPloid BED mask
                // excludes U along with every other non-ACGT FASTA symbol.
                if !matches!(raw, b'A' | b'C' | b'G' | b'T') {
                    match c.assembly_gaps.last_mut() {
                        Some((_, end)) if *end == pos => *end += 1,
                        _ => c.assembly_gaps.push((pos, pos + 1)),
                    }
                }
                c.seq.push(base(raw));
            }
        }
    }
    ensure!(
        !contigs.is_empty() && contigs.iter().all(|c| !c.seq.is_empty()),
        "empty FASTA or contig"
    );
    Ok(contigs)
}
pub fn read_bed(path: &Path) -> Result<Bed> {
    let mut bed = Bed::new();
    let file = fs::File::open(path)?;
    let source: Box<dyn std::io::Read> = if path
        .extension()
        .is_some_and(|s| s.eq_ignore_ascii_case("gz"))
    {
        Box::new(flate2::read::MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    for line in BufReader::new(source).lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let mut cols = line.split_whitespace();
        let name = cols.next().unwrap();
        let a = cols.next().context("missing BED start")?.parse()?;
        let b = cols.next().context("missing BED end")?.parse()?;
        ensure!(a <= b, "invalid BED span in {}", path.display());
        if a == b {
            continue;
        }
        bed.entry(name.into()).or_default().push((a, b));
    }
    Ok(bed)
}
fn encode(s: &[u8]) -> Option<u64> {
    s.iter().try_fold(0, |v, &b| {
        if b < 4 {
            Some((v << 2) | b as u64)
        } else {
            None
        }
    })
}
struct Index<'a> {
    contigs: &'a [Contig],
    width: usize,
    buckets: HashMap<u64, Vec<(usize, usize)>>,
}
impl<'a> Index<'a> {
    fn new(contigs: &'a [Contig], k: usize) -> Self {
        // Every K-window contains at least three complete aligned seeds for E=2.
        let width = ((k + 1) / 4).clamp(1, 31);
        let mut buckets: HashMap<_, Vec<_>> = HashMap::new();
        for (id, c) in contigs.iter().enumerate() {
            for (i, chunk) in c.seq.chunks_exact(width).enumerate() {
                if let Some(key) = encode(chunk) {
                    buckets.entry(key).or_default().push((id, i * width));
                }
            }
        }
        Self {
            contigs,
            width,
            buckets,
        }
    }
    // Index lookups are shared by all K-windows covering a given seed.
    fn seeds<'b>(&'b self, seq: &[u8], id: Option<usize>) -> Vec<(usize, &'b [(usize, usize)])> {
        let mut out = vec![];
        let mut key = 0;
        let mut valid = 0;
        let mask = (1u64 << (2 * self.width)) - 1;
        for (end, &b) in seq.iter().enumerate() {
            if b > 3 {
                valid = 0;
                key = 0;
                continue;
            }
            key = ((key << 2) | u64::from(b)) & mask;
            valid += 1;
            if valid < self.width {
                continue;
            }
            let pos = end + 1 - self.width;
            if let Some(hits) = self.buckets.get(&key) {
                if hits.len() == 1 && Some(hits[0].0) == id && hits[0].1 == pos {
                    continue;
                }
                out.push((pos, hits.as_slice()));
            }
        }
        out
    }
    fn extra_hit(
        &self,
        seq: &[u8],
        pos: usize,
        k: usize,
        seeds: &[(usize, &[(usize, usize)])],
        id: Option<usize>,
    ) -> bool {
        let i = seeds.partition_point(|&(p, _)| p < pos);
        for &(anchor, hits) in &seeds[i..] {
            if anchor > pos + k - self.width {
                break;
            }
            let offset = anchor - pos;
            for &(target_id, target_pos) in hits {
                if Some(target_id) == id && target_pos == anchor {
                    continue;
                }
                let Some(start) = target_pos.checked_sub(offset) else {
                    continue;
                };
                if let Some(target) = self.contigs[target_id].seq.get(start..start + k) {
                    if seq[pos..pos + k]
                        .iter()
                        .zip(target)
                        .filter(|(a, b)| **a == 4 || a != b)
                        .take(3)
                        .count()
                        <= 2
                    {
                        return true;
                    }
                }
            }
        }
        false
    }
}
fn merge(mut spans: Vec<Span>) -> Vec<Span> {
    spans.sort_unstable();
    let mut out: Vec<Span> = vec![];
    for (a, b) in spans {
        if let Some(last) = out.last_mut() {
            if a <= last.1 {
                last.1 = last.1.max(b);
                continue;
            }
        }
        out.push((a, b))
    }
    out
}
fn mask(contigs: &[Contig], k: usize, minimum: usize, mut excluded: Bed) -> Bed {
    let idx = Index::new(contigs, k);
    let mut bed = Bed::new();
    for (id, c) in contigs.iter().enumerate() {
        let n = c.seq.len();
        if n < k {
            continue;
        }
        let reverse: Vec<_> = c
            .seq
            .iter()
            .rev()
            .map(|&b| if b < 4 { 3 - b } else { 4 })
            .collect();
        let forward_seeds = idx.seeds(&c.seq, Some(id));
        let reverse_seeds = idx.seeds(&reverse, None);
        let gaps: Vec<_> = c
            .seq
            .iter()
            .enumerate()
            .filter_map(|(i, &x)| (x == 4).then_some(i))
            .collect();
        let unique: Vec<bool> = (0..=n - k)
            .into_par_iter()
            .map(|i| {
                let g = gaps.partition_point(|&p| p < i);
                gaps.get(g + 2).is_none_or(|&p| p >= i + k)
                    && !idx.extra_hit(&c.seq, i, k, &forward_seeds, Some(id))
                    && !idx.extra_hit(&reverse, n - i - k, k, &reverse_seeds, None)
            })
            .collect();
        let mut denied = excluded.remove(&c.name).unwrap_or_default();
        denied.extend(
            c.assembly_gaps
                .iter()
                .map(|&(a, b)| (a.saturating_sub(k - 1), n.min(b.saturating_add(k - 1)))),
        );
        let denied = merge(denied);
        let mut j = 0;
        let mut i = 0;
        let mut spans = vec![];
        while i < unique.len() {
            if !unique[i] {
                i += 1;
                continue;
            }
            let mut a = i + k - 1;
            while i < unique.len() && unique[i] {
                i += 1
            }
            let b = i;
            if a >= b {
                continue;
            }
            while j < denied.len() && denied[j].1 <= a {
                j += 1
            }
            for &(l, r) in &denied[j..] {
                if l >= b {
                    break;
                }
                if l.saturating_sub(a) >= minimum {
                    spans.push((a, l))
                }
                a = a.max(r);
                if a >= b {
                    break;
                }
            }
            if b.saturating_sub(a) >= minimum {
                spans.push((a, b))
            }
        }
        bed.insert(c.name.clone(), spans);
    }
    bed
}
fn bed_bytes(bed: &Bed) -> String {
    use std::fmt::Write;
    let mut s = String::new();
    for (c, spans) in bed {
        for (a, b) in spans {
            writeln!(s, "{c}\t{a}\t{b}").unwrap()
        }
    }
    s
}
fn panels(mask: &Bed, root: &Path) -> Result<(usize, Vec<Value>)> {
    let mut blocks = BTreeMap::new();
    let mut eligible = 0;
    for (chrom, spans) in mask {
        for &(a, b) in spans {
            let len = b - a;
            if len < 300 {
                continue;
            }
            eligible += len;
            let mut start = a;
            while start < b {
                let block = start / 5_000_000;
                let stop = b.min((block + 1) * 5_000_000);
                while stop - start >= 300 {
                    let end = if stop - start < 10_300 {
                        stop
                    } else {
                        start + 10_000
                    };
                    blocks.entry((chrom, block)).or_insert_with(Vec::new).push((
                        Reverse(len),
                        start,
                        end,
                    ));
                    start = end
                }
                start = stop;
            }
        }
    }
    let mut queues: VecDeque<_> = blocks
        .into_iter()
        .map(|((c, _), mut rows)| {
            rows.sort_unstable();
            (c, rows.into_iter())
        })
        .collect();
    let mut selected = Bed::new();
    let mut bases = 0;
    let mut stages = vec![];
    for mb in [20, 50, 100] {
        while bases < mb * 1_000_000 {
            let Some((c, mut rows)) = queues.pop_front() else {
                break;
            };
            if let Some((_, a, b)) = rows.next() {
                selected.entry(c.clone()).or_default().push((a, b));
                bases += b - a;
                if rows.len() > 0 {
                    queues.push_back((c, rows))
                }
            }
        }
        let file = format!("details/panels/analysis_panel_{mb}mb.bed");
        let merged = selected
            .iter()
            .map(|(c, x)| (c.clone(), merge(x.clone())))
            .collect();
        atomic(&root.join(&file), bed_bytes(&merged).as_bytes())?;
        stages.push(json!({"name":format!("{mb}mb"),"bases":bases,"bed":file}));
        if queues.is_empty() {
            break;
        }
    }
    Ok((eligible, stages))
}
pub fn run(p: &Prepare) -> Result<()> {
    ensure!(
        p.kmer >= 3 && p.min_region_length > 0 && p.threads > 0,
        "invalid prepare parameters"
    );
    let root = &p.out;
    let reference = fs::canonicalize(&p.reference)?;
    let excluded: Vec<_> = p
        .exclude_bed
        .iter()
        .map(|x| Ok(json!([identity(x)?, checksum(x)?])))
        .collect::<Result<_>>()?;
    let reference_id = identity(&reference)?;
    let sha = checksum(&reference)?;
    let req = json!({"reference":reference_id,"sha256":sha,"k":p.kmer,"minimum":p.min_region_length,"exclusions":excluded,"implementation":"rust-1"});
    let _lock = lock_request(root, &req)?;
    if root.join("assets.json").exists() {
        validate_assets(root)?;
        return Ok(());
    }
    let contigs = fasta(&reference)?;
    let mut excluded = Bed::new();
    for path in &p.exclude_bed {
        for (c, spans) in read_bed(path)? {
            let seq = contigs
                .iter()
                .find(|x| x.name == c)
                .context("excluded BED contig missing from reference")?;
            ensure!(
                spans.iter().all(|x| x.1 <= seq.seq.len()),
                "excluded BED exceeds contig"
            );
            excluded.entry(c).or_default().extend(spans);
        }
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(p.threads)
        .build()?;
    let mask = pool.install(|| mask(&contigs, p.kmer, p.min_region_length, excluded));
    let bases: usize = mask.values().flatten().map(|(a, b)| b - a).sum();
    atomic(
        &root.join("mappable_regions.bed"),
        bed_bytes(&mask).as_bytes(),
    )?;
    let (eligible, stages) = panels(&mask, root)?;
    let link = root.join("reference.fa");
    if link.symlink_metadata().is_err() {
        std::os::unix::fs::symlink(&reference, &link)?
    }
    ensure!(
        fs::canonicalize(&link)? == reference,
        "reference link changed"
    );
    let cpath = std::ffi::CString::new(link.as_os_str().as_encoded_bytes())?;
    ensure!(
        unsafe { rust_htslib::htslib::fai_build(cpath.as_ptr()) } == 0,
        "FASTA indexing failed"
    );
    let mut hashes = BTreeMap::new();
    for f in ["mappable_regions.bed", "reference.fa.fai"]
        .into_iter()
        .chain(stages.iter().map(|s| s["bed"].as_str().unwrap()))
    {
        hashes.insert(f, checksum(&root.join(f))?);
    }
    json_file(
        &root.join("assets.json"),
        &json!({"schema":2,"version":"0.10.5","reference":reference_id,"reference_sha256":sha,"kmer_length":p.kmer,"min_region_length":p.min_region_length,"mismatches":2,"high_mappability_bases":bases,"eligible_bases":eligible,"stages":stages,"sha256":hashes}),
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    // Independent exhaustive search includes reverse self-hits, N/N mismatches,
    // every target seed alignment, short contigs and repeats shared by contigs.
    #[test]
    fn seed_search_matches_exhaustive_hamming_distance() {
        let sequences = [
            "ACGTGGTCGTTANTGCACAACGTCGACGTA",
            "TACGTCGACGTTGTGCANYAACGACCT",
            "G",
        ];
        let contigs: Vec<_> = sequences
            .iter()
            .enumerate()
            .map(|(i, s)| Contig {
                name: i.to_string(),
                seq: s.bytes().map(base).collect(),
                assembly_gaps: vec![],
            })
            .collect();
        for k in 3..=18 {
            let idx = Index::new(&contigs, k);
            for (id, c) in contigs.iter().enumerate().filter(|(_, c)| c.seq.len() >= k) {
                let rev: Vec<_> = c
                    .seq
                    .iter()
                    .rev()
                    .map(|&x| if x < 4 { 3 - x } else { 4 })
                    .collect();
                let seeds = idx.seeds(&c.seq, Some(id));
                let rev_seeds = idx.seeds(&rev, None);
                for (pos, query) in c.seq.windows(k).enumerate() {
                    let r = c.seq.len() - pos - k;
                    let rq = &rev[r..r + k];
                    let matches = contigs
                        .iter()
                        .flat_map(|c| c.seq.windows(k))
                        .map(|target| {
                            [query, rq]
                                .iter()
                                .filter(|q| {
                                    q.iter()
                                        .zip(target)
                                        .filter(|(a, b)| **a == 4 || a != b)
                                        .count()
                                        <= 2
                                })
                                .count()
                        })
                        .sum::<usize>();
                    let unique = query.iter().filter(|&&b| b == 4).count() <= 2
                        && !idx.extra_hit(&c.seq, pos, k, &seeds, Some(id))
                        && !idx.extra_hit(&rev, r, k, &rev_seeds, None);
                    assert_eq!(unique, matches == 1, "k={k}, contig={id}, pos={pos}");
                }
            }
        }
    }
}
