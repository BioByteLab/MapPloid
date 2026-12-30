use crate::{
    atomic, cache, checksum, counts, identity, json_file, member, model, read_json, report,
    validate_assets, verify, Call,
};
use anyhow::{anyhow, bail, ensure, Context, Result};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, HashSet},
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
};
const FIELDS: [&str; 6] = [
    "sample",
    "predicted_ploidy",
    "status",
    "selected_sites",
    "delta_bic",
    "analyzed_region_mb",
];
pub(crate) fn tsv(path: &Path, rows: &[Value], fields: &[&str]) -> Result<()> {
    let mut out = fields.join("\t");
    out.push('\n');
    for r in rows {
        out.push_str(
            &fields
                .iter()
                .map(|s| report::value(&r[s]).replace(['\r', '\t', '\n'], " "))
                .collect::<Vec<_>>()
                .join("\t"),
        );
        out.push('\n')
    }
    atomic(path, out.as_bytes())
}
fn signature(c: &Call) -> Result<Value> {
    Ok(
        json!({"engine":"mapploid-rust-1","assets":identity(&c.assets.join("assets.json"))?,"assets_sha256":checksum(&c.assets.join("assets.json"))?,
 "filters":{"allele_min":c.allele_min,"allele_max":c.allele_max,"min_depth":c.min_depth,"max_depth":c.max_depth,"min_mapq":c.min_mapq,"min_baseq":c.min_baseq,"pair_purity":c.pair_purity,"min_allele_reads":c.min_allele_reads},
 "keep_details":c.keep_details,"output_schema":cache::OUTPUT_SCHEMA}),
    )
}
fn hashes(root: &Path, files: &[String]) -> Result<Value> {
    let mut out = BTreeMap::new();
    for f in files {
        out.insert(f, checksum(&member(root, f)?)?);
    }
    Ok(json!(out))
}
fn list_files(root: &Path, dir: &Path, out: &mut Vec<String>) -> Result<()> {
    for entry in fs::read_dir(dir)? {
        let e = entry?;
        let p = e.path();
        if e.file_type()?.is_dir() {
            list_files(root, &p, out)?
        } else if p.file_name().unwrap() != "complete.json" {
            out.push(
                p.strip_prefix(root)?
                    .to_str()
                    .context("invalid output filename")?
                    .to_string(),
            )
        }
    }
    Ok(())
}
fn valid_sample(s: &str) -> Result<()> {
    ensure!(
        !s.is_empty()
            && s != "."
            && s != ".."
            && s.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b)),
        "invalid sample name {s}"
    );
    Ok(())
}
fn empty(reason: &str) -> Value {
    json!({"predicted_ploidy":"UNCERTAIN","selected_sites":0,"delta_bic":null,"uncertainty_reasons":reason,"warnings":"NONE"})
}
fn failure(s: &str, e: &str) -> Value {
    json!({"sample":s,"status":"FAILED","predicted_ploidy":"NA","selected_sites":"NA","analyzed_region_mb":"NA","delta_bic":"NA","reason":e,"warnings":"NONE"})
}
fn bam_identity(bam: &Path) -> Result<Value> {
    let idx = [
        PathBuf::from(format!("{}.bai", bam.display())),
        bam.with_extension("bai"),
        PathBuf::from(format!("{}.csi", bam.display())),
        bam.with_extension("csi"),
    ]
    .into_iter()
    .find(|p| p.is_file())
    .context("BAM index is missing")?;
    Ok(json!({"bam":identity(bam)?,"index":identity(&idx)?,"index_sha256":checksum(&idx)?}))
}
fn details(dir: &Path, sample: &str, m: &Value) -> Result<()> {
    fs::create_dir_all(dir)?;
    json_file(&dir.join("run_manifest.json"), m)?;
    let label = |p: &Value| match p.as_u64() {
        Some(4) => "M4P".to_owned(),
        Some(n) => format!("M{n}"),
        None => "NA".to_owned(),
    };
    let hyp = |p: &Value| p.as_u64().map(|n| format!("{n}x")).unwrap_or("NA".into());
    for (key, file, fields) in [
        (
            "bootstrap",
            "bootstrap",
            vec![
                "replicate",
                "sites",
                "best_ploidy",
                "bic_2x",
                "bic_3x",
                "bic_4x",
                "status",
            ],
        ),
        (
            "blocks",
            "block_summary",
            vec!["block", "chrom", "selected_sites"],
        ),
        (
            "chromosomes",
            "chromosome_support",
            vec![
                "chrom",
                "sites",
                "best_model",
                "best_hypothesis",
                "delta_bic",
                "bic_2x",
                "bic_3x",
                "bic_4x",
                "status",
            ],
        ),
    ] {
        let mut rows = m[key].as_array().context("missing model rows")?.clone();
        for row in &mut rows {
            if key == "bootstrap" {
                row["best_ploidy"] = json!(hyp(&row["best_ploidy"]))
            } else if key == "chromosomes" {
                row["best_model"] = json!(label(&row["best_ploidy"]));
                row["best_hypothesis"] = json!(hyp(&row["best_ploidy"]));
            }
        }
        tsv(&dir.join(format!("{sample}.{file}.tsv")), &rows, &fields)?;
    }
    let mut fits = vec![];
    let best = m["fits"]
        .as_object()
        .unwrap()
        .values()
        .filter_map(|x| x["bic"].as_f64())
        .fold(f64::INFINITY, f64::min);
    for model in ["2", "3", "4"] {
        let mut row = m["fits"][model].clone();
        row["delta_bic"] = json!(row["bic"].as_f64().unwrap() - best);
        row["model"] = json!(if model == "4" {
            "M4P".into()
        } else {
            format!("M{model}")
        });
        row["ploidy"] = json!(format!("{model}x"));
        fits.push(row)
    }
    tsv(
        &dir.join(format!("{sample}.model_comparison.tsv")),
        &fits,
        &[
            "model",
            "ploidy",
            "log_likelihood",
            "bic",
            "delta_bic",
            "rho",
            "outer_fraction",
            "converged",
            "iterations",
        ],
    )?;
    let mut e = m["result"].clone();
    for p in [2, 3, 4] {
        e[format!("bootstrap_{p}x")] =
            json!(m["bootstrap_votes"][format!("{p}x")].as_f64().unwrap() / 100.);
    }
    tsv(
        &dir.join(format!("{sample}.ploidy_result.tsv")),
        std::slice::from_ref(&e),
        &[
            "sample",
            "predicted_ploidy",
            "best_model",
            "best_hypothesis",
            "bootstrap_support",
            "delta_bic",
            "selected_sites",
            "available_sites",
            "blocks",
            "informative_chromosomes",
            "chromosome_agreement",
            "sensitivity_best_hypothesis",
            "bootstrap_2x",
            "bootstrap_3x",
            "bootstrap_4x",
            "qc_status",
            "uncertainty_reasons",
            "warnings",
        ],
    )?;
    let mut s = String::from("metric\tvalue\n");
    for (key, v) in [
        ("primary_a_min", json!(4. / 7.)),
        ("sensitivity_a_min", json!(0.5001)),
        ("primary_best_model", e["best_model"].clone()),
        (
            "sensitivity_best_model",
            json!(match e["sensitivity_best_hypothesis"].as_str() {
                Some("2x") => "M2",
                Some("3x") => "M3",
                _ => "M4P",
            }),
        ),
        ("sensitivity_4x_bic", m["sensitivity_4x_fit"]["bic"].clone()),
        (
            "sensitivity_4x_outer_fraction",
            m["sensitivity_4x_fit"]["outer_fraction"].clone(),
        ),
    ] {
        writeln!(s, "{key}\t{}", report::value(&v))?
    }
    atomic(
        &dir.join(format!("{sample}.model_sensitivity.tsv")),
        s.as_bytes(),
    )
}
fn cleanup(root: &Path, count: usize, keep: bool) -> Result<()> {
    if !keep {
        for i in 1..=count {
            let d = root.join(format!("stage_{i}"));
            if d.exists() {
                fs::remove_dir_all(d)?
            }
        }
    }
    Ok(())
}
fn append_log(root: &Path, message: &str) -> Result<()> {
    use std::io::Write;
    fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(root.join("run.log"))?
        .write_all(message.as_bytes())?;
    Ok(())
}
fn log_record(root: &Path, record: &Value) -> Result<()> {
    let mut summary = record.clone();
    if let Some(stages) = summary["stages"].as_array_mut() {
        for stage in stages {
            if let Some(model) = stage["model"].as_object_mut() {
                for key in ["frequency_profile", "chromosomes", "bootstrap", "blocks"] {
                    model.remove(key);
                }
            }
            stage.as_object_mut().unwrap().remove("chromosomes");
        }
    }
    append_log(
        root,
        &format!(
            "Run settings and diagnostics:\n{}\n",
            serde_json::to_string_pretty(&summary)?
        ),
    )
}

fn single(
    c: &Call,
    assets: &Value,
    base_req: &Value,
    sample: &str,
    bam: &Path,
    root: &Path,
) -> Result<Value> {
    valid_sample(sample)?;
    let req = json!({"workflow":"call","sample":sample,"bam":std::path::absolute(bam)?,"settings":base_req});
    let (_lock, work) = cache::open(root, &req)?;
    let input_path = work.join("input.json");
    let marker = work.join("complete.json");
    cache::verify_complete(root, &work)?;
    if input_path.exists() {
        ensure!(
            bam_identity(bam)? == read_json(&input_path)?,
            "BAM or index changed, use a new output directory"
        )
    }
    let stages = assets["stages"].as_array().unwrap();
    if marker.exists() {
        cleanup(&work, stages.len(), c.keep_details)?;
        return Ok(read_json(&work.join("run.json"))?["result"].clone());
    }
    let mut history = vec![];
    let mut record = json!({"version":"0.10.5","implementation":"rust","output_schema":cache::OUTPUT_SCHEMA,"htslib":unsafe{std::ffi::CStr::from_ptr(rust_htslib::htslib::hts_version())}.to_str()?,"request":req,"state":"RUNNING","stages":[]});
    let run = work.join("run.json");
    json_file(&run, &record)?;
    append_log(
        root,
        &format!(
            "MapPloid {}: starting/resuming {sample}\nRun cache: {}\nRequested settings: {req}\n",
            env!("CARGO_PKG_VERSION"),
            work.display()
        ),
    )?;
    let result = (|| -> Result<Value> {
        ensure!(bam.is_file(), "BAM does not exist: {}", bam.display());
        json_file(&input_path, &bam_identity(bam)?)?;
        let mut last_bed = None;
        let mut extra_files = vec![];
        for (i, stage) in stages.iter().enumerate() {
            let bed = member(&c.assets, stage["bed"].as_str().unwrap())?;
            let dir = work.join(format!("stage_{}", i + 1));
            fs::create_dir_all(&dir)?;
            let cp = dir.join("complete.json");
            let summary = if cp.exists() {
                let v = read_json(&cp)?;
                verify(&work, &v["sha256"])?;
                v["summary"].clone()
            } else {
                let (names, sites, counts) =
                    counts::analyze(c, bam, &bed, sample, &dir.join("counts"))?;
                let (evidence, m) = if sites.is_empty() {
                    let reason = if stage["bases"] == 0 {
                        "NO_ELIGIBLE_REGIONS"
                    } else if counts["extraction"]["acgt_observations"] == 0 {
                        "NO_COVERAGE"
                    } else {
                        "NO_VALID_SITES"
                    };
                    (empty(reason), Value::Null)
                } else {
                    let m = model::infer(c, &names, sites, sample)?;
                    if c.keep_details {
                        details(&dir.join("model"), sample, &m)?
                    }
                    (m["result"].clone(), m)
                };
                let summary = json!({"stage":i+1,"region_bases":stage["bases"],"counts":counts,"model":m,"evidence":evidence,"chromosomes":m["chromosomes"]});
                let mut files = vec![];
                list_files(&work, &dir, &mut files)?;
                json_file(
                    &cp,
                    &json!({"summary":summary,"sha256":hashes(&work,&files)?}),
                )?;
                summary
            };
            let done = summary["evidence"]["predicted_ploidy"] != "UNCERTAIN";
            history.push(summary);
            last_bed = Some(bed);
            if c.keep_details {
                list_files(&work, &dir, &mut extra_files)?;
                extra_files.push(cp.strip_prefix(&work)?.to_str().unwrap().into())
            }
            record["stages"] = json!(history);
            json_file(&run, &record)?;
            if done {
                break;
            }
        }
        let last = history.last().context("empty stages")?;
        let e = &last["evidence"];
        let predicted = &e["predicted_ploidy"];
        let row = json!({"sample":sample,"status":if predicted=="UNCERTAIN"{"UNCERTAIN"}else{"CALLED"},"predicted_ploidy":predicted,"selected_sites":e["selected_sites"],"delta_bic":if e["delta_bic"].is_null(){json!("NA")}else{e["delta_bic"].clone()},"analyzed_region_mb":last["region_bases"].as_u64().unwrap() as f64/1e6,"reason":e["uncertainty_reasons"],"warnings":e["warnings"]});
        atomic(&root.join("regions.bed"), &fs::read(last_bed.unwrap())?)?;
        tsv(
            &root.join("result.tsv"),
            std::slice::from_ref(&row),
            &FIELDS,
        )?;
        record["state"] = json!("COMPLETE");
        record["result"] = row.clone();
        json_file(&run, &record)?;
        report::chromosome_table(root, &row, last)?;
        let mut files = report::sample(root, &row, last)?;
        log_record(root, &record)?;
        files.extend(
            [
                "result.tsv",
                "regions.bed",
                "run.log",
                "chromosome_support.tsv",
            ]
            .map(str::to_string),
        );
        extra_files.extend(["request.json", "input.json", "run.json"].map(str::to_string));
        json_file(
            &marker,
            &json!({"output_schema":cache::OUTPUT_SCHEMA,
            "sha256":hashes(root,&files)?,"cache_sha256":hashes(&work,&extra_files)?}),
        )?;
        Ok(row)
    })();
    match result {
        Ok(row) => {
            cleanup(&work, stages.len(), c.keep_details)?;
            Ok(row)
        }
        Err(err) => {
            let row = failure(sample, &format!("{err:#}"));
            record["state"] = json!("FAILED");
            record["result"] = row.clone();
            record["error"] = json!(format!("{err:#}"));
            json_file(&run, &record)?;
            tsv(
                &root.join("result.tsv"),
                std::slice::from_ref(&row),
                &FIELDS,
            )?;
            report::chromosome_table(root, &row, &Value::Null)?;
            report::sample(root, &row, &Value::Null)?;
            log_record(root, &record)?;
            Err(err)
        }
    }
}
// Run the normal single-sample entry point in an isolated process.
fn batch_sample(c: &Call, sample: &str, bam: &Path) -> Result<Value> {
    let root = c.out.join("samples").join(sample);
    let mut cmd = std::process::Command::new(std::env::current_exe()?);
    cmd.env("RAYON_NUM_THREADS", "1")
        .arg("call")
        .arg("--bam")
        .arg(bam)
        .arg("--sample")
        .arg(sample)
        .arg("--assets")
        .arg(&c.assets)
        .arg("--out")
        .arg(&root)
        .arg("--allele-min")
        .arg(c.allele_min.to_string())
        .arg("--allele-max")
        .arg(c.allele_max.to_string())
        .arg("--min-depth")
        .arg(c.min_depth.to_string())
        .arg("--min-mapq")
        .arg(c.min_mapq.to_string())
        .arg("--min-baseq")
        .arg(c.min_baseq.to_string())
        .arg("--min-allele-reads")
        .arg(c.min_allele_reads.to_string())
        .arg("--pair-purity")
        .arg(c.pair_purity.to_string());
    if let Some(n) = c.max_depth {
        cmd.arg("--max-depth").arg(n.to_string());
    }
    if c.keep_details {
        cmd.arg("--keep-details");
    }
    if c.export_figures {
        cmd.arg("--export-figures");
    }
    let output = cmd.output()?;
    ensure!(
        output.status.success(),
        "worker {}: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr).trim()
    );
    let record = read_json(&cache::directory(&root)?.join("run.json"))?;
    Ok(record["result"].clone())
}

fn batch(c: &Call, req: &Value, list: &Path) -> Result<()> {
    let list = fs::canonicalize(list)?;
    let mut entries = vec![];
    let mut seen = HashSet::new();
    for raw in fs::read_to_string(&list)?
        .trim_start_matches('\u{feff}')
        .lines()
    {
        let s = raw.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let expanded = if let Some(p) = s.strip_prefix("~/") {
            PathBuf::from(std::env::var_os("HOME").context("missing home directory")?).join(p)
        } else {
            PathBuf::from(s)
        };
        let p = list.parent().unwrap().join(expanded);
        let p = fs::canonicalize(&p).unwrap_or(p);
        ensure!(
            p.extension().is_some_and(|x| x.eq_ignore_ascii_case("bam")),
            "expected one BAM path per line"
        );
        let sample = p
            .file_stem()
            .unwrap()
            .to_str()
            .context("invalid BAM name")?
            .to_owned();
        valid_sample(&sample)?;
        ensure!(seen.insert(sample.clone()), "duplicate sample {sample}");
        entries.push((sample, p))
    }
    ensure!(!entries.is_empty(), "empty BAM list");
    let (_lock, work) = cache::open(
        &c.out,
        &json!({"workflow":"batch","list":identity(&list)?,"list_sha256":checksum(&list)?,"settings":req}),
    )?;
    let marker = work.join("complete.json");
    cache::verify_complete(&c.out, &work)?;
    if marker.exists() {
        fs::remove_file(&marker)?;
    }
    let mut failed = 0;
    let mut rows = vec![];
    let mut fields = FIELDS.to_vec();
    fields.push("result_file");
    let mut log = format!(
        "MapPloid {}: starting/resuming batch\nRun cache: {}\nRequested settings: {req}\n",
        env!("CARGO_PKG_VERSION"),
        work.display()
    );
    let next = std::sync::atomic::AtomicUsize::new(0);
    let workers = c.threads.map_or(4, |n| n.get()).min(entries.len());
    let mut ordered = BTreeMap::new();
    std::thread::scope(|scope| -> Result<()> {
        let (tx, rx) = std::sync::mpsc::channel();
        for _ in 0..workers {
            let (tx, entries, next) = (tx.clone(), &entries, &next);
            scope.spawn(move || loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some((sample, bam)) = entries.get(i) else {
                    break;
                };
                if tx.send((i, batch_sample(c, sample, bam))).is_err() {
                    break;
                }
            });
        }
        drop(tx);
        for (index, result) in rx {
            let sample = &entries[index].0;
            let mut row = result.unwrap_or_else(|err| {
                failed += 1;
                failure(sample, &format!("{err:#}"))
            });
            row["result_file"] = json!(format!("samples/{sample}/result.tsv"));
            writeln!(
                log,
                "{sample}\t{}\t{}",
                report::value(&row["status"]),
                report::value(&row["reason"])
            )?;
            atomic(&c.out.join("run.log"), log.as_bytes())?;
            ordered.insert(index, row);
            rows = ordered.values().cloned().collect();
            tsv(&c.out.join("result.tsv"), &rows, &fields)?;
            let state = if rows.len() < entries.len() {
                "RUNNING"
            } else if failed == 0 {
                "COMPLETE"
            } else {
                "COMPLETE_WITH_ERRORS"
            };
            json_file(
                &work.join("run.json"),
                &json!({"output_schema":cache::OUTPUT_SCHEMA,"state":state,"total":entries.len(),"completed":rows.len(),"failed":failed,"results":rows}),
            )?;
            let mut html = report::table(&rows, &FIELDS);
            html.push_str("<ul>");
            for r in &rows {
                let name = r["sample"].as_str().unwrap();
                write!(
                    html,
                    "<li><a href='samples/{name}/report.html'>{name}</a></li>"
                )?
            }
            html.push_str(
                "</ul><p><a href='result.tsv'>Result TSV</a> · <a href='run.log'>Run log</a></p>",
            );
            atomic(
                &c.out.join("report.html"),
                report::page("MapPloid batch results", &html).as_bytes(),
            )?;
        }
        Ok(())
    })?;
    atomic(&c.out.join("run.log"), log.as_bytes())?;
    if failed > 0 {
        bail!(
            "{failed} sample(s) failed; see {}",
            c.out.join("result.tsv").display()
        )
    }
    let files = ["result.tsv", "report.html", "run.log"].map(str::to_string);
    let state_files = ["request.json", "run.json"].map(str::to_string);
    json_file(
        &marker,
        &json!({"output_schema":cache::OUTPUT_SCHEMA,
        "sha256":hashes(&c.out,&files)?,"cache_sha256":hashes(&work,&state_files)?}),
    )?;
    Ok(())
}
pub fn run(c: &Call) -> Result<()> {
    ensure!(
        (0.0..0.5).contains(&c.allele_min)
            && c.allele_max > 0.5
            && c.allele_max <= 1.
            && (0.5..=1.).contains(&c.pair_purity)
            && c.min_depth > 0
            && c.max_depth.is_none_or(|n| n >= c.min_depth)
            && c.min_allele_reads > 0,
        "invalid site filters"
    );
    let assets = validate_assets(&c.assets)?;
    let req = signature(c)?;
    if let Some(bam) = &c.bam {
        let s = c
            .sample
            .as_deref()
            .or_else(|| bam.file_stem()?.to_str())
            .ok_or_else(|| anyhow!("invalid BAM name"))?;
        single(c, &assets, &req, s, bam, &c.out)?;
    } else {
        batch(c, &req, c.bam_list.as_deref().unwrap())?
    }
    println!("{}", c.out.join("result.tsv").display());
    Ok(())
}
