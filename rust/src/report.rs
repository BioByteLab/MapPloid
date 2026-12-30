use crate::atomic;
use anyhow::Result;
use serde_json::Value;
use std::{fmt::Write as _, path::Path};
pub fn value(v: &Value) -> String {
    match v {
        Value::Null => "NA".into(),
        Value::String(s) => s.clone(),
        _ => v.to_string(),
    }
}
pub fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
const STYLE:&str="body{font:16px system-ui,sans-serif;color:#23343b;max-width:960px;margin:3em auto;padding:0 1.2em}table{border-collapse:collapse}td,th{padding:.45em .8em;text-align:left;border-bottom:1px solid #ccd4d8}svg{max-width:100%;height:auto}a{color:#156282}";
pub fn page(title: &str, body: &str) -> String {
    format!("<!doctype html><html lang='en'><meta charset='utf-8'><meta name='viewport' content='width=device-width'><title>{}</title><style>{STYLE}</style><main><h1>{}</h1>{body}</main></html>",escape(title),escape(title))
}
pub fn table(rows: &[Value], keys: &[&str]) -> String {
    let mut s = String::from("<table><thead><tr>");
    for k in keys {
        write!(s, "<th>{}</th>", escape(k)).unwrap()
    }
    s.push_str("</tr></thead><tbody>");
    for row in rows {
        s.push_str("<tr>");
        for k in keys {
            write!(s, "<td>{}</td>", escape(&value(&row[k]))).unwrap()
        }
        s.push_str("</tr>")
    }
    s.push_str("</tbody></table>");
    s
}
fn natural_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i].is_ascii_digit() && b[j].is_ascii_digit() {
            let (start, end) = (i, j);
            while i < a.len() && a[i].is_ascii_digit() {
                i += 1;
            }
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            let mut x = &a[start..i];
            let mut y = &b[end..j];
            while x.len() > 1 && x[0] == b'0' {
                x = &x[1..];
            }
            while y.len() > 1 && y[0] == b'0' {
                y = &y[1..];
            }
            let cmp = x.len().cmp(&y.len()).then(x.cmp(y));
            if cmp != Ordering::Equal {
                return cmp;
            }
        } else {
            let cmp = a[i].to_ascii_lowercase().cmp(&b[j].to_ascii_lowercase());
            if cmp != Ordering::Equal {
                return cmp;
            }
            i += 1;
            j += 1;
        }
    }
    a.len().cmp(&b.len())
}
fn chromosome_rows(row: &Value, stage: &Value) -> Vec<Value> {
    if row["status"] == "FAILED" {
        return vec![];
    }
    let mut rows = stage["model"]["chromosomes"]
        .as_array()
        .cloned()
        .unwrap_or_default();
    for r in &mut rows {
        let ploidy = r["best_ploidy"].as_u64();
        r["sample"] = row["sample"].clone();
        r["best_hypothesis"] = ploidy.map(|p| format!("{p}x")).into();
        r["best_model"] = ploidy
            .map(|p| {
                if p == 4 {
                    "M4P".into()
                } else {
                    format!("M{p}")
                }
            })
            .into();
    }
    rows.sort_by(|a, b| {
        natural_cmp(
            a["chrom"].as_str().unwrap_or(""),
            b["chrom"].as_str().unwrap_or(""),
        )
    });
    rows
}
pub fn chromosome_table(root: &Path, row: &Value, stage: &Value) -> Result<()> {
    crate::workflow::tsv(
        &root.join("chromosome_support.tsv"),
        &chromosome_rows(row, stage),
        &[
            "sample",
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
    )
}
pub fn sample(root: &Path, row: &Value, stage: &Value) -> Result<Vec<String>> {
    let sample = row["sample"].as_str().unwrap();
    let mut files = vec!["report.html".into()];
    let mut body = table(
        std::slice::from_ref(row),
        &[
            "predicted_ploidy",
            "status",
            "selected_sites",
            "delta_bic",
            "analyzed_region_mb",
        ],
    );
    for k in ["reason", "warnings"] {
        if let Some(s) = row[k].as_str() {
            if s != "NONE" {
                write!(body, "<p><b>{k}</b> {}</p>", escape(s)).unwrap();
            }
        }
    }
    if row["status"] != "FAILED" {
        body.push_str("<h2>Model evidence</h2><p>A call requires at least 25,000 selected sites, a BIC difference of at least 10 between the best and second-best models, and convergence of all three main models.</p>");
        body.push_str(&table(
            std::slice::from_ref(&stage["evidence"]),
            &[
                "best_hypothesis",
                "available_sites",
                "bootstrap_support",
                "informative_chromosomes",
                "chromosome_agreement",
                "qc_status",
            ],
        ));
        if let Some(fig) = crate::figure::evidence(&stage["model"], sample)? {
            body.push_str(&fig.svg());
            for (ext, bytes) in [("pdf", fig.pdf()?), ("png", fig.png()?)] {
                let name = format!("evidence.{ext}");
                atomic(&root.join(&name), &bytes)?;
                write!(body, " <a href='{name}'>{name}</a>").unwrap();
                files.push(name);
            }
        }
    }
    let rows = chromosome_rows(row, stage);
    if !rows.is_empty() {
        body.push_str("<details><summary>Chromosome support</summary>");
        body.push_str(&table(
            &rows,
            &["chrom", "sites", "best_hypothesis", "delta_bic", "status"],
        ));
        body.push_str("</details>");
    }
    body.push_str("<footer><p>Output schema 5 · <a href='result.tsv'>Result TSV</a> · <a href='run.log'>Run log</a> · <a href='chromosome_support.tsv'>Chromosome support TSV</a>");
    if root.join("regions.bed").is_file() {
        body.push_str(" · <a href='regions.bed'>Analysis regions</a>");
    }
    body.push_str("</p></footer>");
    atomic(
        &root.join("report.html"),
        page(&format!("MapPloid | {sample}"), &body).as_bytes(),
    )?;
    Ok(files)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    #[test]
    fn chromosome_table_preserves_names_statuses_and_orders_naturally() {
        let row = json!({"sample":"sample","status":"CALLED"});
        let stage = json!({"model":{"chromosomes":[
            {"chrom":"chr10_long_scaffold_name","sites":100,"best_ploidy":null,"status":"TOO_FEW_SITES"},
            {"chrom":"chr2","sites":300,"best_ploidy":4,"status":"PASS"},
            {"chrom":"chr1","sites":300,"best_ploidy":3,"status":"LOW_DELTA_BIC"}]}});
        let rows = chromosome_rows(&row, &stage);
        assert_eq!(rows[0]["chrom"], "chr1");
        assert_eq!(rows[1]["best_model"], "M4P");
        assert_eq!(rows[2]["chrom"], "chr10_long_scaffold_name");
        assert_eq!(value(&rows[2]["best_hypothesis"]), "NA");
        assert_eq!(rows[0]["status"], "LOW_DELTA_BIC");
    }
}
