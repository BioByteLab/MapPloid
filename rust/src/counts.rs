use crate::{atomic, json_file, prepare::read_bed, Call};
use anyhow::{ensure, Context, Result};
use flate2::{write::GzEncoder, Compression};
use rust_htslib::{
    bam::{self, Read},
    htslib,
};
use serde_json::{json, Value};
use std::{
    collections::BTreeMap,
    ffi::c_void,
    fs,
    io::{BufWriter, Read as IoRead, Seek, SeekFrom, Write},
    path::Path,
};

struct Stream {
    reader: bam::Reader,
    record: bam::Record,
    min_mapq: u8,
    panels: Vec<Vec<(usize, usize)>>,
}
unsafe extern "C" fn next_record(data: *mut c_void, out: *mut htslib::bam1_t) -> i32 {
    // HTSlib invokes this synchronously, with the live Stream passed to bam_mplp_init.
    let s = &mut *(data as *mut Stream);
    loop {
        match s.reader.read(&mut s.record) {
            None => return -1,
            Some(Err(_)) => return -2,
            Some(Ok(())) => {
                let r = &s.record;
                if r.flags() & (4 | 256 | 512 | 1024 | 2048) != 0
                    || r.mapq() < s.min_mapq
                    || (r.is_paired() && !r.is_proper_pair())
                {
                    continue;
                }
                let Some(spans) = s.panels.get(r.tid() as usize) else {
                    continue;
                };
                let start = r.pos().max(0) as usize;
                let j = spans.partition_point(|&(_, b)| b <= start);
                if j == spans.len() || spans[j].0 >= htslib::bam_endpos(r.inner()) as usize {
                    continue;
                }
                return if htslib::bam_copy1(out, r.inner()).is_null() {
                    -2
                } else {
                    0
                };
            }
        }
    }
}
struct Pileup(htslib::bam_mplp_t);
impl Drop for Pileup {
    fn drop(&mut self) {
        unsafe { htslib::bam_mplp_destroy(self.0) }
    }
}
#[derive(Clone)]
pub struct Site {
    pub tid: usize,
    pub pos: usize,
    pub major: u32,
    pub minor: u32,
}
struct Candidate {
    site: Site,
    counts: [u32; 4],
    raw: u32,
    reference: u8,
}
struct FastaLine {
    n: usize,
    offset: u64,
    bases: usize,
    width: usize,
}
struct Reference {
    file: fs::File,
    entries: BTreeMap<String, FastaLine>,
    cache: Vec<u8>,
    tid: usize,
    start: usize,
}
impl Reference {
    fn open(root: &Path) -> Result<Self> {
        let mut entries = BTreeMap::new();
        for row in fs::read_to_string(root.join("reference.fa.fai"))?.lines() {
            let f: Vec<_> = row.split('\t').collect();
            ensure!(f.len() >= 5, "invalid FAI");
            let info = FastaLine {
                n: f[1].parse()?,
                offset: f[2].parse()?,
                bases: f[3].parse()?,
                width: f[4].parse()?,
            };
            ensure!(
                info.bases > 0 && info.width >= info.bases,
                "invalid FAI layout"
            );
            entries.insert(f[0].into(), info);
        }
        Ok(Self {
            entries,
            file: fs::File::open(root.join("reference.fa"))?,
            cache: vec![],
            tid: usize::MAX,
            start: 0,
        })
    }
    fn base(&mut self, name: &str, tid: usize, pos: usize) -> Result<u8> {
        if self.tid != tid || pos < self.start || pos - self.start >= self.cache.len() {
            let e = &self.entries[name];
            let end = (pos + 65536).min(e.n);
            let offset = |p: usize| e.offset + ((p / e.bases) * e.width + p % e.bases) as u64;
            self.file.seek(SeekFrom::Start(offset(pos)))?;
            self.cache
                .resize((offset(end - 1) - offset(pos) + 1) as usize, 0);
            self.file.read_exact(&mut self.cache)?;
            self.cache.retain(|&b| b != b'\n' && b != b'\r');
            ensure!(
                self.cache.len() == end - pos,
                "FASTA record disagrees with FAI"
            );
            self.tid = tid;
            self.start = pos;
        }
        Ok(self.cache[pos - self.start].to_ascii_uppercase())
    }
}
fn quantile(h: &BTreeMap<u32, usize>, p: f64) -> u32 {
    let target = (h.values().sum::<usize>() as f64 * p).ceil() as usize;
    let mut n = 0;
    for (&d, &v) in h {
        n += v;
        if n >= target {
            return d;
        }
    }
    0
}
pub fn analyze(
    c: &Call,
    bam_path: &Path,
    bed_path: &Path,
    sample: &str,
    dir: &Path,
) -> Result<(Vec<String>, Vec<Site>, Value)> {
    let mut reference = Reference::open(&c.assets)?;
    let _index = bam::IndexedReader::from_path(bam_path).context("BAM index missing or invalid")?;
    let reader = bam::Reader::from_path(bam_path)?;
    ensure!(
        unsafe { htslib::hts_check_EOF(reader.htsfile()) } == 1,
        "BAM is truncated or missing its EOF block"
    );
    let header = reader.header();
    ensure!(
        std::str::from_utf8(header.as_bytes())?
            .lines()
            .any(|l| l.starts_with("@HD\t") && l.split('\t').any(|f| f == "SO:coordinate")),
        "BAM must declare coordinate sorting"
    );
    let names: Vec<_> = header
        .target_names()
        .into_iter()
        .map(|n| std::str::from_utf8(n).map(str::to_string))
        .collect::<std::result::Result<_, _>>()?;
    ensure!(
        names.len() == reference.entries.len(),
        "BAM and reference dictionaries differ"
    );
    let mut bed = read_bed(bed_path)?;
    let mut panels = vec![];
    let mut panel_bases = 0;
    for (i, n) in names.iter().enumerate() {
        let e = reference
            .entries
            .get(n)
            .context("BAM contig absent from FASTA")?;
        ensure!(
            Some(e.n as u64) == header.target_len(i as u32),
            "BAM and reference lengths differ"
        );
        let spans = bed.remove(n).unwrap_or_default();
        let mut last = 0;
        for &(a, b) in &spans {
            ensure!(last <= a && b <= e.n, "invalid panel bounds");
            last = b;
            panel_bases += b - a
        }
        panels.push(spans)
    }
    ensure!(bed.is_empty(), "unknown panel contig");
    let mut stream = Stream {
        reader,
        record: bam::Record::new(),
        min_mapq: c.min_mapq,
        panels,
    };
    let mut ptr = &mut stream as *mut Stream as *mut c_void;
    let handle = unsafe { htslib::bam_mplp_init(1, Some(next_record), &mut ptr) };
    ensure!(!handle.is_null(), "cannot allocate pileup");
    let it = Pileup(handle);
    unsafe {
        ensure!(
            htslib::bam_mplp_init_overlaps(it.0) == 0,
            "cannot initialize overlap handling"
        );
        htslib::bam_mplp_set_maxcnt(it.0, 1_000_000)
    }
    let mut hist = BTreeMap::new();
    let mut categories: BTreeMap<_, BTreeMap<u32, usize>> = BTreeMap::new();
    let mut candidates = vec![];
    let mut pileup_sites = 0;
    let mut observations = 0u64;
    while panel_bases > 0 {
        let (mut tid, mut pos, mut n, mut rows) = (0, 0, 0, std::ptr::null());
        let rc = unsafe { htslib::bam_mplp64_auto(it.0, &mut tid, &mut pos, &mut n, &mut rows) };
        ensure!(rc >= 0, "invalid or unordered BAM during pileup");
        if rc == 0 {
            break;
        }
        let (tid, pos) = (tid as usize, pos as usize);
        let spans = &stream.panels[tid];
        let i = spans.partition_point(|&(_, b)| b <= pos);
        if i == spans.len() || pos < spans[i].0 {
            continue;
        }
        let reference_base = reference.base(&names[tid], tid, pos)?;
        let mut counts = [0u32; 4];
        let mut raw = 0;
        // Rows and their BAM records remain valid until the next mplp iteration.
        for p in unsafe { std::slice::from_raw_parts(rows, n as usize) } {
            let r = bam::Record::from_inner(p.b);
            let q = p.qpos as usize;
            if r.qual().get(q).copied().unwrap_or(0) < c.min_baseq {
                continue;
            }
            raw += 1;
            if p.is_del() != 0 || p.is_refskip() != 0 || q >= r.seq_len() {
                continue;
            }
            let mut b = r.seq()[q];
            if b == b'=' {
                b = reference_base
            }
            if let Some(index) = b"ACGT".iter().position(|&x| x == b) {
                counts[index] += 1
            }
        }
        let depth: u32 = counts.iter().sum();
        *hist.entry(depth).or_default() += 1;
        observations += u64::from(depth);
        pileup_sites += 1;
        let mut ordered = counts;
        ordered.sort_unstable_by(|a, b| b.cmp(a));
        let (major, minor) = (ordered[0], ordered[1]);
        let pair = major + minor;
        let fraction = |v: u32, total: u32| f64::from(v) / f64::from(total);
        let category = if minor == 0 {
            "not_biallelic"
        } else if counts
            .iter()
            .filter(|&&x| fraction(x, depth) >= c.allele_min)
            .count()
            > 2
        {
            "multiallelic"
        } else if fraction(pair, depth) < c.pair_purity {
            "low_pair_purity"
        } else if [major, minor]
            .iter()
            .any(|&v| !(c.allele_min..=c.allele_max).contains(&fraction(v, pair)))
        {
            "not_biallelic"
        } else {
            candidates.push(Candidate {
                site: Site {
                    tid,
                    pos: pos + 1,
                    major,
                    minor,
                },
                counts,
                raw,
                reference: reference_base,
            });
            "candidate"
        };
        *categories
            .entry(category)
            .or_default()
            .entry(depth)
            .or_default() += 1;
    }
    let low: usize = hist.range(..=c.min_depth).map(|x| x.1).sum();
    let mut positive = hist.clone();
    positive.remove(&0);
    let median = quantile(&positive, 0.5);
    let q05 = quantile(&positive, 0.05);
    let q995 = quantile(&positive, 0.995);
    let mut deviations = BTreeMap::new();
    for (&d, &v) in &positive {
        *deviations.entry(d.abs_diff(median)).or_default() += v
    }
    let mad = quantile(&deviations, 0.5);
    let automatic = if mad == 0 {
        q995
    } else {
        q995.min((median as f64 + 6. * 1.4826 * mad as f64).ceil() as u32)
    };
    let max = c.max_depth.unwrap_or(automatic.max(c.min_depth));
    let candidate_count = candidates.len();
    let mut sites = vec![];
    let mut out = if c.keep_details {
        fs::create_dir_all(dir)?;
        Some(GzEncoder::new(
            BufWriter::new(fs::File::create(
                dir.join(format!("{sample}.biallelic_sites.tsv.gz")),
            )?),
            Compression::fast(),
        ))
    } else {
        None
    };
    if let Some(w) = &mut out {
        writeln!(w,"chrom\tposition\tref\tmpileup_depth\tdepth\tA\tC\tG\tT\tpair_depth\tpair_purity\tresidual_count\tallele1\tallele1_count\tallele1_frequency\tallele2\tallele2_count\tallele2_frequency\tminor_baf")?
    }
    let mut low_support = 0;
    for entry in candidates {
        let s = entry.site;
        let depth: u32 = entry.counts.iter().sum();
        if depth <= c.min_depth || depth > max {
            continue;
        }
        if s.minor < c.min_allele_reads {
            low_support += 1;
            continue;
        }
        if let Some(w) = &mut out {
            let mut order = [0, 1, 2, 3];
            order.sort_by_key(|&i| std::cmp::Reverse(entry.counts[i]));
            let pair = s.major + s.minor;
            let fa = s.major as f64 / pair as f64;
            let fb = s.minor as f64 / pair as f64;
            writeln!(w,"{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{:.6}\t{:.6}",names[s.tid],s.pos,entry.reference as char,entry.raw,depth,entry.counts[0],entry.counts[1],entry.counts[2],entry.counts[3],pair,pair as f64/depth as f64,depth-pair,b"ACGT"[order[0]] as char,s.major,fa,b"ACGT"[order[1]] as char,s.minor,fb,fb)?
        }
        sites.push(s);
    }
    if let Some(w) = out {
        w.finish()?.flush()?
    }
    let mut filters = json!({"retained_sites":sites.len(),"low_depth":low,"high_depth":hist.iter().filter(|(d,_)|**d>max).map(|(_,n)|n).sum::<usize>(),"low_allele_support":low_support});
    for label in ["not_biallelic", "low_pair_purity", "multiallelic"] {
        filters[label] = json!(categories
            .get(label)
            .into_iter()
            .flatten()
            .filter(|(d, _)| **d > c.min_depth && **d <= max)
            .map(|(_, n)| n)
            .sum::<usize>())
    }
    let min_source = if positive.is_empty() {
        "NO_COVERAGE"
    } else {
        "user"
    };
    let max_source = if positive.is_empty() {
        "NO_COVERAGE"
    } else if c.max_depth.is_some() {
        "user"
    } else if automatic < c.min_depth {
        "min(Q99.5, median+6*1.4826*MAD);clamped_to_user_min"
    } else {
        "min(Q99.5, median+6*1.4826*MAD)"
    };
    let thresholds = json!({"depth_median":median,"depth_mad":mad,"depth_q05":q05,"depth_q995":q995,"min_depth":c.min_depth,"max_depth":max,"min_depth_source":min_source,"max_depth_source":max_source,"min_depth_inclusive":false,"allele_min":c.allele_min,"allele_max":c.allele_max,"pair_purity":c.pair_purity,"min_allele_reads":c.min_allele_reads,"mask_bases":panel_bases,"zero_depth_inferred":true});
    *hist.entry(0).or_default() += panel_bases - pileup_sites;
    let info = json!({"extraction":{"acgt_observations":observations,"candidate_sites":candidate_count,"pileup_sites":pileup_sites},"thresholds":thresholds,"filtering":filters});
    if c.keep_details {
        let mut table = String::from("depth\tsite_count\tfraction\n");
        for (d, n) in hist {
            table.push_str(&format!(
                "{d}\t{n}\t{:.8}\n",
                n as f64 / panel_bases.max(1) as f64
            ))
        }
        atomic(
            &dir.join(format!("{sample}.depth_distribution.tsv")),
            table.as_bytes(),
        )?;
        for (file, header, v) in [
            ("thresholds", "metric\tvalue", &thresholds),
            ("filter_summary", "metric\tcount", &filters),
        ] {
            let mut table = format!("{header}\n");
            if file == "filter_summary" {
                table.push_str(&format!("pileup_sites\t{pileup_sites}\n"));
            }
            for (k, x) in v.as_object().unwrap() {
                let val = match x.as_bool() {
                    Some(true) => "True".into(),
                    Some(false) => "False".into(),
                    None => crate::report::value(x),
                };
                table.push_str(&format!("{k}\t{val}\n"))
            }
            atomic(&dir.join(format!("{sample}.{file}.tsv")), table.as_bytes())?
        }
        json_file(&dir.join("run_manifest.json"), &info)?
    }
    Ok((names, sites, info))
}
