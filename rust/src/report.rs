use crate::atomic;
use anyhow::Result;
use flate2::{write::ZlibEncoder, Compression};
use font8x8::{UnicodeFonts, BASIC_FONTS};
use serde_json::Value;
use std::{fmt::Write as _, io::Write as _, path::Path};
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
type Color = [u8; 3];
const INK: Color = [35, 52, 59];
const COLORS: [Color; 4] = [[60, 70, 80], [12, 112, 129], [187, 76, 28], [118, 73, 151]];
enum Mark {
    Line(f64, f64, f64, f64, Color),
    Text(f64, f64, String),
}
struct Figure {
    w: usize,
    h: usize,
    marks: Vec<Mark>,
}
impl Figure {
    fn text(&mut self, x: f64, y: f64, s: impl Into<String>) {
        self.marks.push(Mark::Text(x, y, s.into()))
    }
    fn line(&mut self, x: f64, y: f64, u: f64, v: f64, color: Color) {
        self.marks.push(Mark::Line(x, y, u, v, color))
    }
    fn svg(&self) -> String {
        let mut s=format!("<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {} {}' aria-label='Model evidence'>",self.w,self.h);
        for m in &self.marks {
            match m{Mark::Line(x,y,u,v,[r,g,b])=>write!(s,"<path d='M{x:.2} {y:.2}L{u:.2} {v:.2}' stroke='rgb({r},{g},{b})' fill='none'/>"),
    Mark::Text(x,y,t)=>write!(s,"<text x='{x}' y='{y}' font-family='sans-serif' font-size='10'>{}</text>",escape(t))}.unwrap()
        }
        s.push_str("</svg>");
        s
    }
    fn pdf(&self) -> Vec<u8> {
        let mut stream = String::new();
        let h = self.h as f64;
        for m in &self.marks {
            match m {
                Mark::Line(x, y, u, v, [r, g, b]) => writeln!(
                    stream,
                    "{:.3} {:.3} {:.3} RG {x:.2} {:.2} m {u:.2} {:.2} l S",
                    *r as f64 / 255.,
                    *g as f64 / 255.,
                    *b as f64 / 255.,
                    h - y,
                    h - v
                ),
                Mark::Text(x, y, t) => writeln!(
                    stream,
                    "BT /F1 10 Tf {x:.2} {:.2} Td ({}) Tj ET",
                    h - y,
                    t.replace('\\', "\\\\")
                        .replace('(', "\\(")
                        .replace(')', "\\)")
                ),
            }
            .unwrap()
        }
        let objects=["<< /Type /Catalog /Pages 2 0 R >>".into(),"<< /Type /Pages /Kids [3 0 R] /Count 1 >>".into(),format!("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {} {}] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>",self.w,self.h),"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".into(),format!("<< /Length {} >>\nstream\n{stream}endstream",stream.len())];
        let mut out = String::from("%PDF-1.4\n");
        let mut offsets = vec![];
        for (i, obj) in objects.iter().enumerate() {
            offsets.push(out.len());
            writeln!(out, "{} 0 obj\n{obj}\nendobj", i + 1).unwrap()
        }
        let offset = out.len();
        out.push_str("xref\n0 6\n0000000000 65535 f \n");
        for p in offsets {
            writeln!(out, "{p:010} 00000 n ").unwrap()
        }
        write!(
            out,
            "trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n{offset}\n%%EOF\n"
        )
        .unwrap();
        out.into_bytes()
    }
    fn png(&self) -> Result<Vec<u8>> {
        let scale = 300. / 72.;
        let w = (self.w as f64 * scale).round() as usize;
        let h = (self.h as f64 * scale).round() as usize;
        let stride = 1 + 3 * w;
        let mut pixels = vec![255; stride * h];
        for row in pixels.chunks_exact_mut(stride) {
            row[0] = 0
        }
        let mut dot = |x: i32, y: i32, c: Color| {
            if x >= 0 && y >= 0 && (x as usize) < w && (y as usize) < h {
                let k = y as usize * stride + 1 + 3 * x as usize;
                pixels[k..k + 3].copy_from_slice(&c)
            }
        };
        for m in &self.marks {
            match m {
                Mark::Line(x, y, u, v, c) => {
                    let (dx, dy) = ((u - x) * scale, (v - y) * scale);
                    let n = dx.abs().max(dy.abs()).ceil().max(1.) as usize;
                    for i in 0..=n {
                        let t = i as f64 / n as f64;
                        let px = (x * scale + t * dx).round() as i32;
                        let py = (y * scale + t * dy).round() as i32;
                        for a in -1..=1 {
                            for b in -1..=1 {
                                dot(px + a, py + b, *c)
                            }
                        }
                    }
                }
                Mark::Text(x, y, s) => {
                    let unit = 4;
                    let mut px = (x * scale) as i32;
                    let py = (y * scale) as i32 - 8 * unit;
                    for ch in s.chars() {
                        if let Some(glyph) = BASIC_FONTS.get(ch) {
                            for (j, row) in glyph.iter().enumerate() {
                                for col in 0..8 {
                                    if row & (1 << col) != 0 {
                                        for a in 0..unit {
                                            for b in 0..unit {
                                                dot(
                                                    px + col * unit + a,
                                                    py + j as i32 * unit + b,
                                                    INK,
                                                )
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        px += 8 * unit
                    }
                }
            }
        }
        fn chunk(out: &mut Vec<u8>, tag: &[u8; 4], data: &[u8]) {
            out.extend((data.len() as u32).to_be_bytes());
            out.extend(tag);
            out.extend(data);
            let mut c = crc32fast::Hasher::new();
            c.update(tag);
            c.update(data);
            out.extend(c.finalize().to_be_bytes())
        }
        let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
        let mut header = Vec::new();
        header.extend((w as u32).to_be_bytes());
        header.extend((h as u32).to_be_bytes());
        header.extend([8, 2, 0, 0, 0]);
        chunk(&mut out, b"IHDR", &header);
        let mut density = Vec::new();
        density.extend(11811u32.to_be_bytes());
        density.extend(11811u32.to_be_bytes());
        density.push(1);
        chunk(&mut out, b"pHYs", &density);
        let mut z = ZlibEncoder::new(Vec::new(), Compression::fast());
        z.write_all(&pixels)?;
        chunk(&mut out, b"IDAT", &z.finish()?);
        chunk(&mut out, b"IEND", &[]);
        Ok(out)
    }
}
fn figures(profile: &Value, sample: &str) -> Option<Figure> {
    let obs = profile["observed"].as_array()?;
    let edges = profile["edges"].as_array()?;
    let mut fig = Figure {
        w: 490,
        h: 260,
        marks: vec![],
    };
    fig.text(25., 18., format!("Allele-frequency evidence | {sample}"));
    let series = [
        obs,
        profile["fitted_models"]["2"].as_array()?,
        profile["fitted_models"]["3"].as_array()?,
        profile["fitted_models"]["4"].as_array()?,
    ];
    let max = series
        .iter()
        .flat_map(|s| s.iter())
        .filter_map(Value::as_f64)
        .fold(0., f64::max);
    if max <= 0. {
        return None;
    }
    fig.line(48., 201., 463., 201., INK);
    fig.line(48., 48., 48., 201., INK);
    fig.text(10., 53., format!("{max:.2}"));
    fig.text(27., 204., "0");
    fig.text(48., 218., format!("{:.2}", edges.first()?.as_f64()?));
    fig.text(438., 218., "0.50");
    fig.text(173., 241., "Minor allele frequency");
    for (i, s) in series.iter().enumerate() {
        let mut prev = None;
        for (j, p) in s.iter().enumerate() {
            let x = 48. + 415. * (j as f64 + 0.5) / s.len() as f64;
            let y = 201. - 150. * p.as_f64()? / max;
            if let Some((a, b)) = prev {
                fig.line(a, b, x, y, COLORS[i])
            }
            prev = Some((x, y))
        }
        let x = 55. + 100. * i as f64;
        fig.line(x, 34., x + 12., 34., COLORS[i]);
        fig.text(
            x + 17.,
            37.,
            ["Observed", "2x model", "3x model", "4x model"][i],
        );
    }
    Some(fig)
}
pub fn sample(root: &Path, row: &Value, stage: &Value, export: bool) -> Result<Vec<String>> {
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
                write!(body, "<p><b>{k}</b> {}</p>", escape(s)).unwrap()
            }
        }
    }
    if let Some(rows) = stage["model"]["chromosomes"].as_array() {
        body.push_str("<h2>Model evidence</h2><p>A call requires at least 25,000 selected sites and a BIC difference of at least 10 between the best and second-best models.</p>");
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
        // Keep each export readable for assemblies with many reference sequences.
        for (page_no, group) in rows.chunks(24).enumerate() {
            let Some(mut fig) = figures(&stage["model"]["frequency_profile"], sample) else {
                break;
            };
            fig.text(32., 261., "Chromosome model support");
            fig.text(32., 280., "Sequence");
            fig.text(221., 280., "Best");
            fig.text(280., 280., "Delta BIC");
            fig.text(375., 280., "Status");
            for (j, r) in group.iter().enumerate() {
                let y = 298. + 15. * j as f64;
                fig.text(
                    32.,
                    y,
                    value(&r["chrom"]).chars().take(23).collect::<String>(),
                );
                fig.text(
                    221.,
                    y,
                    r["best_ploidy"]
                        .as_u64()
                        .map(|n| format!("{n}x"))
                        .unwrap_or_else(|| "NA".into()),
                );
                fig.text(
                    280.,
                    y,
                    r["delta_bic"]
                        .as_f64()
                        .map(|n| format!("{n:.1}"))
                        .unwrap_or_else(|| "NA".into()),
                );
                fig.text(375., y, value(&r["status"]));
            }
            fig.h = 310 + 15 * group.len();
            body.push_str(&fig.svg());
            if export {
                let stem = if page_no == 0 {
                    "evidence".into()
                } else {
                    format!("evidence_{:03}", page_no + 1)
                };
                for (ext, bytes) in [("pdf", fig.pdf()), ("png", fig.png()?)] {
                    let name = format!("figures/{stem}.{ext}");
                    atomic(&root.join(&name), &bytes)?;
                    write!(body, " <a href='{name}'>{name}</a>").unwrap();
                    files.push(name);
                }
            }
        }
    }
    if let Some(rows) = stage["model"]["chromosomes"].as_array() {
        body.push_str("<h2>Chromosome support</h2>");
        body.push_str(&table(
            rows,
            &["chrom", "sites", "best_ploidy", "delta_bic", "status"],
        ))
    }
    body.push_str(
        "<p><a href='result.tsv'>Result TSV</a> · <a href='details/run.json'>Run details</a></p>",
    );
    atomic(
        &root.join("report.html"),
        page(&format!("MapPloid | {sample}"), &body).as_bytes(),
    )?;
    Ok(files)
}
