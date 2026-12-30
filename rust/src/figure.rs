//! One vector scene rendered to SVG, embedded-font PDF and antialiased 600 dpi PNG.
use anyhow::{Context, Result};
use flate2::{write::ZlibEncoder, Compression};
use fontdue::{Font, FontSettings};
use serde_json::Value;
use std::{collections::BTreeMap, fmt::Write as _, io::Write as _, sync::OnceLock};

const REGULAR: &[u8] = include_bytes!("../assets/fonts/LiberationSans-Regular.ttf");
const BOLD: &[u8] = include_bytes!("../assets/fonts/LiberationSans-Bold.ttf");
type Color = [u8; 3];
const INK: Color = [0, 0, 0];
const GRAY: Color = [213, 213, 213];
const COLORS: [Color; 3] = [[88, 127, 155], [195, 142, 97], [109, 146, 121]];
fn fonts() -> &'static [Font; 2] {
    static FONTS: OnceLock<[Font; 2]> = OnceLock::new();
    FONTS.get_or_init(|| {
        [REGULAR, BOLD]
            .map(|bytes| Font::from_bytes(bytes, FontSettings::default()).expect("bundled font"))
    })
}
fn width(s: &str, size: f64, bold: bool) -> f64 {
    s.chars()
        .map(|ch| {
            fonts()[bold as usize]
                .metrics(ch, size as f32)
                .advance_width as f64
        })
        .sum()
}
fn base64(bytes: &[u8]) -> String {
    const ABC: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::new();
    for b in bytes.chunks(3) {
        let v = ((b[0] as u32) << 16)
            | ((b.get(1).copied().unwrap_or(0) as u32) << 8)
            | b.get(2).copied().unwrap_or(0) as u32;
        for i in 0..4 {
            out.push(if i > b.len() {
                '='
            } else {
                ABC[((v >> (18 - 6 * i)) & 63) as usize] as char
            });
        }
    }
    out
}
fn compressed(bytes: &[u8]) -> Result<Vec<u8>> {
    let mut z = ZlibEncoder::new(Vec::new(), Compression::default());
    z.write_all(bytes)?;
    Ok(z.finish()?)
}
fn stream(bytes: &[u8], attributes: &str) -> Result<Vec<u8>> {
    let data = compressed(bytes)?;
    let mut out = format!(
        "<< /Length {} /Filter /FlateDecode {attributes} >>\nstream\n",
        data.len()
    )
    .into_bytes();
    out.extend(data);
    out.extend(b"\nendstream");
    Ok(out)
}
#[derive(Clone)]
enum Mark {
    Line(f64, f64, f64, f64, Color, f64, bool),
    Rect(f64, f64, f64, f64, Color),
    Text(f64, f64, String, f64, bool, bool), // last flag: rotate counterclockwise
}
pub struct Figure {
    w: f64,
    h: f64,
    marks: Vec<Mark>,
}
impl Figure {
    fn text(&mut self, x: f64, y: f64, s: impl Into<String>, size: f64, bold: bool) {
        self.marks
            .push(Mark::Text(x, y, s.into(), size, bold, false));
    }
    fn line(&mut self, x: f64, y: f64, u: f64, v: f64, c: Color, lw: f64, dotted: bool) {
        self.marks.push(Mark::Line(x, y, u, v, c, lw, dotted));
    }
    fn rect(&mut self, x: f64, y: f64, w: f64, h: f64, c: Color) {
        self.marks.push(Mark::Rect(x, y, w, h, c));
    }
    fn frame(&mut self, x: f64, y: f64, w: f64, h: f64, c: Color, lw: f64) {
        for (a, b, u, v) in [
            (x, y, x + w, y),
            (x + w, y, x + w, y + h),
            (x + w, y + h, x, y + h),
            (x, y + h, x, y),
        ] {
            self.line(a, b, u, v, c, lw, false);
        }
    }
    pub fn svg(&self) -> String {
        let mut s = format!("<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {:.4} {:.4}' role='img' aria-label='Model evidence'><style>", self.w,self.h);
        for (bold, bytes) in [(false, REGULAR), (true, BOLD)] {
            write!(s,"@font-face{{font-family:MapPloidSans;font-weight:{};src:url(data:font/ttf;base64,{}) format('truetype')}}",if bold {700}else{400},base64(bytes)).unwrap();
        }
        s.push_str("</style>");
        for m in &self.marks {
            match m {
                Mark::Line(x,y,u,v,[r,g,b],lw,dot) => write!(s,"<path d='M{x:.4} {y:.4}L{u:.4} {v:.4}' stroke='rgb({r},{g},{b})' stroke-width='{lw}' {} fill='none'/>",if *dot {"stroke-dasharray='0.8 1.6'"}else{""}),
                Mark::Rect(x,y,w,h,[r,g,b]) => write!(s,"<rect x='{x}' y='{y}' width='{w}' height='{h}' fill='rgb({r},{g},{b})'/>"),
                Mark::Text(x,y,t,size,bold,rotate) => write!(s,"<text x='{x}' y='{y}' font-family='MapPloidSans' font-size='{size}' font-weight='{}' {}>{}</text>",if *bold{700}else{400},if *rotate{format!("transform='rotate(-90 {x} {y})'")}else{String::new()},crate::report::escape(t)),
            }.unwrap();
        }
        s.push_str("</svg>");
        s
    }
    pub fn pdf(&self) -> Result<Vec<u8>> {
        let mut content = String::new();
        let mut glyphs: [BTreeMap<u16, char>; 2] = Default::default();
        for m in &self.marks {
            match m {
                Mark::Line(x, y, u, v, [r, g, b], lw, dotted) => writeln!(
                    content,
                    "{:.5} {:.5} {:.5} RG {lw} w {} 0 d {x:.4} {:.4} m {u:.4} {:.4} l S",
                    *r as f64 / 255.,
                    *g as f64 / 255.,
                    *b as f64 / 255.,
                    if *dotted { "[0.8 1.6]" } else { "[]" },
                    self.h - y,
                    self.h - v
                ),
                Mark::Rect(x, y, w, h, [r, g, b]) => writeln!(
                    content,
                    "{:.5} {:.5} {:.5} rg {x:.4} {:.4} {w:.4} {h:.4} re f",
                    *r as f64 / 255.,
                    *g as f64 / 255.,
                    *b as f64 / 255.,
                    self.h - y - h
                ),
                Mark::Text(x, y, t, size, bold, rotate) => {
                    let i = *bold as usize;
                    let mut text = String::new();
                    for ch in t.chars() {
                        let id = fonts()[i].lookup_glyph_index(ch);
                        glyphs[i].insert(id, ch);
                        write!(text, "{id:04X}").unwrap();
                    }
                    writeln!(
                        content,
                        "0 0 0 rg BT /F{i} {size} Tf {} {x:.4} {:.4} Tm <{text}> Tj ET",
                        if *rotate { "0 1 -1 0" } else { "1 0 0 1" },
                        self.h - y
                    )
                }
            }?;
        }
        let mut objects: Vec<Vec<u8>> = vec![
            b"<< /Type /Catalog /Pages 2 0 R >>".to_vec(),
            b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>".to_vec(),
            format!("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {:.5} {:.5}] /Resources << /Font << /F0 5 0 R /F1 10 0 R >> >> /Contents 4 0 R >>",self.w,self.h).into_bytes(),
            stream(content.as_bytes(),"")?,
        ];
        for (i, bytes) in [REGULAR, BOLD].into_iter().enumerate() {
            let id = 5 + 5 * i;
            let name = if i == 0 {
                "LiberationSans"
            } else {
                "LiberationSans-Bold"
            };
            let widths = glyphs[i]
                .iter()
                .map(|(gid, ch)| {
                    format!(
                        "{gid} [{:.3}]",
                        fonts()[i].metrics(*ch, 1000.).advance_width
                    )
                })
                .collect::<Vec<_>>()
                .join(" ");
            let mut cmap=String::from("/CIDInit /ProcSet findresource begin 12 dict begin begincmap /CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def /CMapName /MapPloid-UCS def /CMapType 2 def 1 begincodespacerange <0000> <FFFF> endcodespacerange\n");
            let pairs: Vec<_> = glyphs[i].iter().collect();
            for chunk in pairs.chunks(100) {
                writeln!(cmap, "{} beginbfchar", chunk.len())?;
                for (gid, ch) in chunk {
                    let mut buffer = [0u16; 2];
                    let utf = ch
                        .encode_utf16(&mut buffer)
                        .iter()
                        .map(|x| format!("{x:04X}"))
                        .collect::<String>();
                    writeln!(cmap, "<{gid:04X}> <{utf}>")?;
                }
                cmap.push_str("endbfchar\n");
            }
            cmap.push_str("endcmap CMapName currentdict /CMap defineresource pop end end");
            objects.push(format!("<< /Type /Font /Subtype /Type0 /BaseFont /{name} /Encoding /Identity-H /DescendantFonts [{} 0 R] /ToUnicode {} 0 R >>",id+1,id+4).into_bytes());
            objects.push(format!("<< /Type /Font /Subtype /CIDFontType2 /BaseFont /{name} /CIDSystemInfo << /Registry (Adobe) /Ordering (Identity) /Supplement 0 >> /FontDescriptor {} 0 R /CIDToGIDMap /Identity /W [{widths}] >>",id+2).into_bytes());
            objects.push(format!("<< /Type /FontDescriptor /FontName /{name} /Flags 32 /FontBBox [-1000 -1000 2000 2000] /ItalicAngle 0 /Ascent 1000 /Descent -250 /CapHeight 700 /StemV 80 /FontFile2 {} 0 R >>",id+3).into_bytes());
            objects.push(stream(bytes, &format!("/Length1 {}", bytes.len()))?);
            objects.push(stream(cmap.as_bytes(), "")?);
        }
        let mut out = b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n".to_vec();
        let mut offsets = Vec::new();
        for (i, obj) in objects.iter().enumerate() {
            offsets.push(out.len());
            write!(out, "{} 0 obj\n", i + 1)?;
            out.extend(obj);
            out.extend(b"\nendobj\n");
        }
        let offset = out.len();
        write!(out, "xref\n0 {}\n0000000000 65535 f \n", objects.len() + 1)?;
        for pos in offsets {
            writeln!(out, "{pos:010} 00000 n ")?;
        }
        write!(
            out,
            "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{offset}\n%%EOF\n",
            objects.len() + 1
        )?;
        Ok(out)
    }
    pub fn png(&self) -> Result<Vec<u8>> {
        let scale = 600. / 72.;
        let w = (self.w * scale) as usize;
        let h = (self.h * scale) as usize;
        let stride = 1 + 3 * w;
        let mut pixels = vec![255u8; stride * h];
        for row in pixels.chunks_exact_mut(stride) {
            row[0] = 0;
        }
        let mut dot = |x: i32, y: i32, c: Color, alpha: f64| {
            if x >= 0 && y >= 0 && (x as usize) < w && (y as usize) < h && alpha > 0. {
                let k = y as usize * stride + 1 + 3 * x as usize;
                for i in 0..3 {
                    pixels[k + i] =
                        (pixels[k + i] as f64 * (1. - alpha) + c[i] as f64 * alpha).round() as u8;
                }
            }
        };
        for m in &self.marks {
            match m {
                Mark::Rect(x, y, rw, rh, c) => {
                    let (x0, y0, x1, y1) =
                        (x * scale, y * scale, (x + rw) * scale, (y + rh) * scale);
                    for py in y0.floor() as i32..y1.ceil() as i32 {
                        let a = (y1.min(py as f64 + 1.) - y0.max(py as f64)).max(0.);
                        for px in x0.floor() as i32..x1.ceil() as i32 {
                            let b = (x1.min(px as f64 + 1.) - x0.max(px as f64)).max(0.);
                            dot(px, py, *c, a * b);
                        }
                    }
                }
                Mark::Line(x, y, u, v, c, lw, dotted) => {
                    let (x0, y0, x1, y1) = (x * scale, y * scale, u * scale, v * scale);
                    let (dx, dy) = (x1 - x0, y1 - y0);
                    let len2 = dx * dx + dy * dy;
                    let radius = lw * scale / 2.;
                    for py in (y0.min(y1) - radius - 1.).floor() as i32
                        ..=(y0.max(y1) + radius + 1.).ceil() as i32
                    {
                        for px in (x0.min(x1) - radius - 1.).floor() as i32
                            ..=(x0.max(x1) + radius + 1.).ceil() as i32
                        {
                            let (a, b) = (px as f64 + 0.5 - x0, py as f64 + 0.5 - y0);
                            let t = if len2 == 0. {
                                0.
                            } else {
                                ((a * dx + b * dy) / len2).clamp(0., 1.)
                            };
                            if *dotted && (t * len2.sqrt() / scale) % 2.4 > 0.8 {
                                continue;
                            }
                            let distance = ((a - t * dx).powi(2) + (b - t * dy).powi(2)).sqrt();
                            dot(px, py, *c, (radius + 0.5 - distance).clamp(0., 1.));
                        }
                    }
                }
                Mark::Text(x, y, s, size, bold, rotate) => {
                    let mut advance = 0.;
                    for ch in s.chars() {
                        let (m, bitmap) =
                            fonts()[*bold as usize].rasterize(ch, (size * scale) as f32);
                        for py in 0..m.height {
                            for px in 0..m.width {
                                let dx = advance + m.xmin as f64 + px as f64;
                                let dy = -(m.height as f64) - m.ymin as f64 + py as f64;
                                let (tx, ty) = if *rotate {
                                    (x * scale + dy, y * scale - dx)
                                } else {
                                    (x * scale + dx, y * scale + dy)
                                };
                                dot(
                                    tx.round() as i32,
                                    ty.round() as i32,
                                    INK,
                                    bitmap[py * m.width + px] as f64 / 255.,
                                );
                            }
                        }
                        advance += m.advance_width as f64;
                    }
                }
            }
        }
        fn chunk(out: &mut Vec<u8>, tag: &[u8; 4], data: &[u8]) {
            out.extend((data.len() as u32).to_be_bytes());
            out.extend(tag);
            out.extend(data);
            let mut hash = crc32fast::Hasher::new();
            hash.update(tag);
            hash.update(data);
            out.extend(hash.finalize().to_be_bytes());
        }
        let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
        let mut header = Vec::new();
        header.extend((w as u32).to_be_bytes());
        header.extend((h as u32).to_be_bytes());
        header.extend([8, 2, 0, 0, 0]);
        chunk(&mut out, b"IHDR", &header);
        let mut density = Vec::new();
        density.extend(23622u32.to_be_bytes());
        density.extend(23622u32.to_be_bytes());
        density.push(1);
        chunk(&mut out, b"pHYs", &density);
        chunk(&mut out, b"IDAT", &compressed(&pixels)?);
        chunk(&mut out, b"IEND", &[]);
        Ok(out)
    }
}
fn numbers(v: &Value) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(Value::as_f64).collect()
}
fn comma(v: f64) -> String {
    let raw = format!("{v:.1}");
    let (whole, tail) = raw.split_once('.').unwrap();
    let mut s = String::new();
    for (i, ch) in whole.chars().enumerate() {
        if i > 0 && (whole.len() - i) % 3 == 0 {
            s.push(',');
        }
        s.push(ch);
    }
    format!("{s}.{tail}")
}
pub fn evidence(model: &Value, sample: &str) -> Result<Option<Figure>> {
    let profile = &model["frequency_profile"];
    let Some(obs) = numbers(&profile["observed"]) else {
        return Ok(None);
    };
    let edges = numbers(&profile["edges"]).context("missing frequency bins")?;
    let curves: Vec<Vec<f64>> = (2..=4)
        .map(|p| {
            numbers(&profile["fitted_models"][p.to_string()]).context("missing model distribution")
        })
        .collect::<Result<_>>()?;
    anyhow::ensure!(
        !obs.is_empty()
            && edges.len() == obs.len() + 1
            && curves.iter().all(|x| x.len() == obs.len()),
        "invalid frequency profile dimensions"
    );
    anyhow::ensure!(
        edges.windows(2).all(|x| x[0] < x[1])
            && obs
                .iter()
                .chain(curves.iter().flatten())
                .all(|v| v.is_finite() && *v >= 0.),
        "invalid frequency profile values"
    );
    let ymax = 100.
        * 1.2
        * obs
            .iter()
            .chain(curves.iter().flatten())
            .copied()
            .fold(0., f64::max);
    if ymax <= 0. {
        return Ok(None);
    }
    let mut fig = Figure {
        w: 150. / 25.4 * 72.,
        h: 185. / 25.4 * 72.,
        marks: vec![],
    };
    fig.rect(0., 0., fig.w, fig.h, [255; 3]);
    let title_size = 11f64.min(11. * (fig.w - 30.) / width(sample, 11., true));
    fig.text(
        (fig.w - width(sample, title_size, true)) / 2.,
        15.,
        sample,
        title_size,
        true,
    );
    let (left, right, height) = (34., fig.w - 8., 124.);
    let lo = edges[0];
    let hi = *edges.last().unwrap();
    let x = |f: f64| left + (right - left) * (f - lo) / (hi - lo);
    let mut ticks = vec![(lo, format!("{lo:.2}"))];
    for (v, s) in [(0.25, "1/4"), (1. / 3., "1/3"), (0.4, "0.40"), (0.5, "1/2")] {
        if v >= lo && v <= hi {
            if (v - lo).abs() < 1e-12 {
                ticks[0].1 = s.into();
            } else {
                ticks.push((v, s.into()));
            }
        }
    }
    let raw_step = ymax / 4.;
    let power = 10f64.powf(raw_step.log10().floor());
    let step = [1., 1.5, 2., 2.5, 3., 4., 5., 6., 8., 10.]
        .into_iter()
        .find(|s| s * power >= raw_step)
        .unwrap()
        * power;
    let fits = &model["fits"];
    let best = (2..=4)
        .filter_map(|p| {
            fits[p.to_string()]["bic"]
                .as_f64()
                .filter(|v| v.is_finite())
                .map(|v| (p, v))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1));
    for (i, curve) in curves.iter().enumerate() {
        let p = i + 2;
        let top = 50. + 160. * i as f64;
        let bottom = top + height;
        let y = |percent: f64| bottom - height * percent / ymax;
        for (v, _) in &ticks {
            fig.line(x(*v), top, x(*v), bottom, [205; 3], 0.5, true);
        }
        let mut val = 0.;
        while val <= ymax + 1e-9 {
            fig.line(left, y(val), right, y(val), [205; 3], 0.5, true);
            let label = if step >= 1. {
                format!("{val:.0}")
            } else {
                format!("{val:.1}")
            };
            fig.text(
                left - 6. - width(&label, 8.5, false),
                y(val) + 3.,
                label,
                8.5,
                false,
            );
            fig.line(left - 3., y(val), left, y(val), INK, 0.65, false);
            val += step;
        }
        for j in 0..obs.len() {
            let (a, b, yo) = (x(edges[j]), x(edges[j + 1]), y(obs[j] * 100.));
            fig.rect(a, yo, b - a, bottom - yo, GRAY);
            fig.line(a, yo, b, yo, [173; 3], 0.4, false);
            let previous = if j == 0 { bottom } else { y(obs[j - 1] * 100.) };
            fig.line(a, previous, a, yo, [173; 3], 0.4, false);
        }
        for j in 0..curve.len() {
            let (a, b, yp) = (x(edges[j]), x(edges[j + 1]), y(curve[j] * 100.));
            let previous = if j == 0 {
                bottom
            } else {
                y(curve[j - 1] * 100.)
            };
            fig.line(a, previous, a, yp, COLORS[i], 1.35, false);
            fig.line(a, yp, b, yp, COLORS[i], 1.35, false);
        }
        fig.line(
            right,
            y(curve[curve.len() - 1] * 100.),
            right,
            bottom,
            COLORS[i],
            1.35,
            false,
        );
        fig.frame(left, top, right - left, height, INK, 0.65);
        for (v, label) in &ticks {
            fig.line(x(*v), bottom, x(*v), bottom + 3., INK, 0.65, false);
            if i == 2 {
                fig.text(
                    x(*v) - width(label, 8.5, false) / 2.,
                    bottom + 13.,
                    label.clone(),
                    8.5,
                    false,
                );
            }
        }
        fig.text(left, top - 8., ["a", "b", "c"][i], 12., true);
        fig.text(left + 21., top - 8., format!("{p}x model"), 10., false);
        let mut note =
            if let (Some((_, min)), Some(bic)) = (best, fits[p.to_string()]["bic"].as_f64()) {
                format!("ΔBIC = {}", comma(bic - min))
            } else {
                "ΔBIC = NA".into()
            };
        if best.is_some_and(|(b, _)| b == p) {
            note.push_str("  ·  Best fit");
        }
        if fits[p.to_string()]["converged"] != true {
            note.push_str("  ·  Not converged");
        }
        let size = 8.5f64.min(8.5 * (right - left - 92.) / width(&note, 8.5, false));
        fig.text(
            right - width(&note, size, false),
            top - 8.,
            note,
            size,
            false,
        );
        let (lx, ly) = (left + 4., top + 4.);
        fig.rect(lx, ly, 70., 25., [255; 3]);
        fig.frame(lx, ly, 70., 25., [197; 3], 0.65);
        fig.rect(lx + 4., ly + 4., 14., 6., GRAY);
        fig.frame(lx + 4., ly + 4., 14., 6., [173; 3], 0.4);
        fig.text(lx + 23., ly + 10., "Observed", 8., false);
        fig.line(
            lx + 4.,
            ly + 18.,
            lx + 18.,
            ly + 18.,
            COLORS[i],
            1.35,
            false,
        );
        fig.text(lx + 23., ly + 21., "Fitted model", 8., false);
    }
    let xlabel = "Minor allele fraction";
    fig.text(
        (left + right - width(xlabel, 10., false)) / 2.,
        519.,
        xlabel,
        10.,
        false,
    );
    let ylabel = "Sites per bin (%)";
    fig.marks.push(Mark::Text(
        10.,
        272. + width(ylabel, 10., false) / 2.,
        ylabel.into(),
        10.,
        false,
        true,
    ));
    Ok(Some(fig))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    fn model() -> Value {
        json!({"fits":{"2":{"bic":10.,"converged":true},"3":{"bic":20.,"converged":true},"4":{"bic":30.,"converged":true}},
            "frequency_profile":{"edges":[0.15,0.2,0.35,0.5],"observed":[0.2,0.5,0.3],"fitted_models":{"2":[0.2,0.5,0.3],"3":[0.3,0.4,0.3],"4":[0.3,0.3,0.4]}}})
    }
    #[test]
    fn model_only_panels_have_shared_scales_and_real_bin_edges() {
        let fig = evidence(&model(), "sample").unwrap().unwrap();
        let svg = fig.svg();
        assert_eq!(svg.matches("Best fit").count(), 1);
        for label in [
            "2x model",
            "3x model",
            "4x model",
            "Sites per bin (%)",
            "ΔBIC",
        ] {
            assert!(svg.contains(label));
        }
        assert!(!svg.contains("Chromosome"));
        let first = fig
            .marks
            .iter()
            .find_map(|m| match m {
                Mark::Line(a, _, b, _, c, _, _) if *c == COLORS[0] && b > a => Some((*a, *b)),
                _ => None,
            })
            .unwrap();
        assert!((first.0 - 34.).abs() < 1e-8);
        assert!((first.1 - (34. + (fig.w - 42.) * (0.2 - 0.15) / (0.5 - 0.15))).abs() < 1e-8);
        let pdf = fig.pdf().unwrap();
        let pdf = String::from_utf8_lossy(&pdf);
        assert_eq!(pdf.matches("/FontFile2").count(), 2);
        assert_eq!(pdf.matches("/ToUnicode").count(), 2);
    }
    #[test]
    fn png_dimensions_and_density_match_six_hundred_dpi() {
        let png = evidence(&model(), "sample")
            .unwrap()
            .unwrap()
            .png()
            .unwrap();
        assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
        assert_eq!(u32::from_be_bytes(png[16..20].try_into().unwrap()), 3543);
        assert_eq!(u32::from_be_bytes(png[20..24].try_into().unwrap()), 4370);
        let i = png.windows(4).position(|s| s == b"pHYs").unwrap();
        assert_eq!(
            u32::from_be_bytes(png[i + 4..i + 8].try_into().unwrap()),
            23622
        );
        assert_eq!(fonts()[0].lookup_glyph_index('Δ') != 0, true);
    }
    #[test]
    fn no_data_and_invalid_profiles_do_not_create_misleading_figures() {
        assert!(evidence(&Value::Null, "empty").unwrap().is_none());
        let mut m = model();
        m["frequency_profile"]["edges"] = json!([0.15, 0.5]);
        assert!(evidence(&m, "bad").is_err());
    }
}
