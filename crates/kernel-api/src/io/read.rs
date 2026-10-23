//! Readers of triangle mesh exchange formats: Wavefront OBJ, 3MF (core specification)
//! and glTF 2.0 (`.glb`, or `.gltf` with embedded or resolved buffers).
//!
//! Conception (français) : chaque lecteur rend des « parties » nommées (un objet OBJ, un
//! élément de construction 3MF, une instance de maillage glTF), en millimètres quand le
//! format porte une unité (3MF : attribut `unit` ; glTF : mètres par définition) et telles
//! quelles sinon (OBJ, sans unité). Les transformations (composants 3MF, nœuds glTF) sont
//! appliquées. Aucun lecteur ne panique sur des données malformées : taille d'entrée,
//! nombre de triangles et profondeur d'imbrication sont bornés ([`StlLimits`]), tout index
//! est vérifié. Les normales, couleurs, matériaux et textures sont ignorés.

use super::stl::StlLimits;
use crate::error::{KResult, KernelError};
use gustave_math::Point3;
use std::io::{Cursor, Read};

/// A named triangle soup read from a mesh file (positions in mm when the format has a
/// unit).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MeshPart {
    /// Object, item or node name (may be empty).
    pub name: String,
    /// Vertex positions.
    pub positions: Vec<Point3>,
    /// Triangles as indices into `positions`.
    pub triangles: Vec<[u32; 3]>,
}

/// Maximum nesting of 3MF components and glTF nodes.
const MAX_DEPTH: usize = 32;

fn fmt_err(m: impl Into<String>) -> KernelError {
    KernelError::Format(m.into())
}

fn check_size(data: &[u8], what: &str, limits: &StlLimits) -> KResult<()> {
    if data.len() > limits.max_bytes {
        return Err(KernelError::LimitExceeded(format!(
            "{what} is {} bytes, limit is {}",
            data.len(),
            limits.max_bytes
        )));
    }
    Ok(())
}

/// Running triangle budget shared by every part of a file.
struct Budget {
    left: usize,
    limit: usize,
}

impl Budget {
    fn new(limits: &StlLimits) -> Self {
        Self {
            left: limits.max_triangles,
            limit: limits.max_triangles,
        }
    }

    fn take(&mut self, n: usize) -> KResult<()> {
        if n > self.left {
            return Err(KernelError::LimitExceeded(format!(
                "more than {} triangles",
                self.limit
            )));
        }
        self.left -= n;
        Ok(())
    }
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

// ------------------------------------------------------------------------------ OBJ

/// Reads a Wavefront OBJ file: one part per object (`o`), polygons triangulated as fans,
/// negative (relative) indices accepted; texture coordinates, normals, groups, lines and
/// materials ignored. OBJ has no unit: values are returned as written.
pub fn read_obj(data: &[u8], limits: &StlLimits) -> KResult<Vec<MeshPart>> {
    check_size(data, "OBJ", limits)?;
    let text = String::from_utf8_lossy(data);
    let mut positions: Vec<Point3> = Vec::new();
    // (nom, triangles en indices globaux)
    let mut objects: Vec<(String, Vec<[u32; 3]>)> = vec![(String::new(), Vec::new())];
    let mut budget = Budget::new(limits);
    for (ln, line) in text.lines().enumerate() {
        let line = line.split('#').next().unwrap_or("");
        let mut it = line.split_whitespace();
        let Some(kw) = it.next() else { continue };
        let at = |m: &str| fmt_err(format!("OBJ line {}: {m}", ln + 1));
        match kw {
            "v" => {
                let mut c = [0.0f64; 3];
                for v in &mut c {
                    *v = it
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| at("bad vertex"))?;
                }
                if positions.len() >= limits.max_triangles.saturating_mul(3) {
                    return Err(KernelError::LimitExceeded("too many OBJ vertices".into()));
                }
                positions.push(Point3::new(c[0], c[1], c[2]));
            }
            "o" => {
                let name = it.collect::<Vec<_>>().join(" ");
                match objects.last_mut() {
                    Some(last) if last.1.is_empty() => last.0 = name,
                    _ => objects.push((name, Vec::new())),
                }
            }
            "f" => {
                let mut idx = Vec::new();
                for tok in it {
                    let first = tok.split('/').next().unwrap_or("");
                    let i: i64 = first.parse().map_err(|_| at("bad face index"))?;
                    let n = positions.len() as i64;
                    let abs = if i > 0 { i - 1 } else { n + i };
                    if i == 0 || abs < 0 || abs >= n {
                        return Err(at("face index out of range"));
                    }
                    idx.push(abs as u32);
                }
                if idx.len() < 3 {
                    return Err(at("face with fewer than 3 vertices"));
                }
                budget.take(idx.len() - 2)?;
                let tris = &mut objects.last_mut().ok_or_else(|| at("no object"))?.1;
                for k in 1..idx.len() - 1 {
                    tris.push([idx[0], idx[k], idx[k + 1]]);
                }
            }
            _ => {}
        }
    }
    Ok(objects
        .into_iter()
        .filter(|(_, t)| !t.is_empty())
        .map(|(name, tris)| compact(name, &positions, &tris))
        .collect())
}

/// Keeps only the vertices used by `tris` (first-use order).
fn compact(name: String, positions: &[Point3], tris: &[[u32; 3]]) -> MeshPart {
    let mut map = std::collections::HashMap::new();
    let mut out = MeshPart {
        name,
        ..MeshPart::default()
    };
    for t in tris {
        let mut nt = [0u32; 3];
        for (k, &i) in t.iter().enumerate() {
            nt[k] = *map.entry(i).or_insert_with(|| {
                out.positions.push(positions[i as usize]);
                (out.positions.len() - 1) as u32
            });
        }
        out.triangles.push(nt);
    }
    out
}

// ------------------------------------------------------------------------------ 3MF

/// One XML start (or empty) tag: local name and attributes (prefixes removed, entities
/// decoded). Closing tags have `closing` set.
#[derive(Debug)]
struct Tag {
    name: String,
    attrs: Vec<(String, String)>,
    closing: bool,
    empty: bool,
}

impl Tag {
    fn attr(&self, k: &str) -> Option<&str> {
        self.attrs
            .iter()
            .find(|(n, _)| n == k)
            .map(|(_, v)| v.as_str())
    }
}

fn local(name: &str) -> &str {
    name.rsplit(':').next().unwrap_or(name)
}

fn unescape(s: &str) -> String {
    if !s.contains('&') {
        return s.to_string();
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(i) = rest.find('&') {
        out.push_str(&rest[..i]);
        rest = &rest[i..];
        let Some(end) = rest.find(';') else {
            out.push_str(rest);
            return out;
        };
        let ent = &rest[1..end];
        let ch = match ent {
            "amp" => Some('&'),
            "lt" => Some('<'),
            "gt" => Some('>'),
            "quot" => Some('"'),
            "apos" => Some('\''),
            e if e.starts_with("#x") => u32::from_str_radix(&e[2..], 16)
                .ok()
                .and_then(char::from_u32),
            e if e.starts_with('#') => e[1..].parse().ok().and_then(char::from_u32),
            _ => None,
        };
        match ch {
            Some(c) => out.push(c),
            None => out.push_str(&rest[..=end]),
        }
        rest = &rest[end + 1..];
    }
    out.push_str(rest);
    out
}

/// Minimal XML tag scanner (enough for 3MF model parts: no DTD, text content ignored).
fn xml_tags(xml: &str) -> KResult<Vec<Tag>> {
    let mut out = Vec::new();
    let b = xml.as_bytes();
    let mut i = 0;
    while let Some(off) = xml[i..].find('<') {
        i += off;
        let rest = &xml[i..];
        if rest.starts_with("<!--") {
            let end = rest
                .find("-->")
                .ok_or_else(|| fmt_err("unterminated XML comment"))?;
            i += end + 3;
            continue;
        }
        if rest.starts_with("<![CDATA[") {
            let end = rest
                .find("]]>")
                .ok_or_else(|| fmt_err("unterminated CDATA"))?;
            i += end + 3;
            continue;
        }
        if rest.starts_with("<?") || rest.starts_with("<!") {
            let end = rest
                .find('>')
                .ok_or_else(|| fmt_err("unterminated XML declaration"))?;
            i += end + 1;
            continue;
        }
        // Fin de la balise, en sautant les valeurs entre guillemets.
        let mut j = i + 1;
        let mut quote: Option<u8> = None;
        while j < b.len() {
            match (quote, b[j]) {
                (None, b'"' | b'\'') => quote = Some(b[j]),
                (Some(q), c) if c == q => quote = None,
                (None, b'>') => break,
                _ => {}
            }
            j += 1;
        }
        if j >= b.len() {
            return Err(fmt_err("unterminated XML tag"));
        }
        let inner = &xml[i + 1..j];
        i = j + 1;
        let closing = inner.starts_with('/');
        let empty = inner.ends_with('/');
        let inner = inner.trim_start_matches('/').trim_end_matches('/');
        let name_end = inner
            .find(|c: char| c.is_whitespace())
            .unwrap_or(inner.len());
        let name = local(&inner[..name_end]).to_string();
        let mut attrs = Vec::new();
        let mut a = &inner[name_end..];
        loop {
            a = a.trim_start();
            let Some(eq) = a.find('=') else { break };
            let key = local(a[..eq].trim()).to_string();
            let v = a[eq + 1..].trim_start();
            let q = v.chars().next().filter(|c| *c == '"' || *c == '\'');
            let Some(q) = q else {
                return Err(fmt_err(format!("unquoted XML attribute `{key}`")));
            };
            let end = v[1..]
                .find(q)
                .ok_or_else(|| fmt_err("unterminated XML attribute"))?;
            attrs.push((key, unescape(&v[1..1 + end])));
            a = &v[end + 2..];
        }
        out.push(Tag {
            name,
            attrs,
            closing,
            empty,
        });
    }
    Ok(out)
}

/// 3MF affine transform `m00 m01 m02 m10 m11 m12 m20 m21 m22 m30 m31 m32` (row vectors).
type Affine = [f64; 12];

const IDENTITY: Affine = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];

fn parse_affine(s: Option<&str>) -> KResult<Affine> {
    let Some(s) = s else { return Ok(IDENTITY) };
    let v: Vec<f64> = s
        .split_whitespace()
        .map(|x| x.parse::<f64>().ok().filter(|v| v.is_finite()))
        .collect::<Option<_>>()
        .ok_or_else(|| fmt_err(format!("bad 3MF transform `{s}`")))?;
    v.try_into()
        .map_err(|_| fmt_err(format!("3MF transform needs 12 numbers: `{s}`")))
}

fn apply(m: &Affine, p: Point3) -> Point3 {
    Point3::new(
        p.x * m[0] + p.y * m[3] + p.z * m[6] + m[9],
        p.x * m[1] + p.y * m[4] + p.z * m[7] + m[10],
        p.x * m[2] + p.y * m[5] + p.z * m[8] + m[11],
    )
}

/// `a` then `b` (row vectors: `p · A · B`).
fn compose(a: &Affine, b: &Affine) -> Affine {
    let r =
        |i: usize, j: usize| a[i * 3] * b[j] + a[i * 3 + 1] * b[3 + j] + a[i * 3 + 2] * b[6 + j];
    let mut o = [0.0; 12];
    for i in 0..3 {
        for j in 0..3 {
            o[i * 3 + j] = r(i, j);
        }
    }
    for j in 0..3 {
        o[9 + j] = a[9] * b[j] + a[10] * b[3 + j] + a[11] * b[6 + j] + b[9 + j];
    }
    o
}

#[derive(Debug, Default)]
struct Object3mf {
    name: String,
    kind: String,
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
    components: Vec<(String, Affine)>,
}

fn read_zip_entry(
    zip: &mut zip::ZipArchive<Cursor<&[u8]>>,
    name: &str,
    limits: &StlLimits,
) -> KResult<Option<String>> {
    let mut f = match zip.by_name(name) {
        Ok(f) => f,
        Err(zip::result::ZipError::FileNotFound) => return Ok(None),
        Err(e) => return Err(fmt_err(format!("3MF package: {e}"))),
    };
    if f.size() > limits.max_bytes as u64 {
        return Err(KernelError::LimitExceeded(format!(
            "3MF part `{name}` is {} bytes, limit is {}",
            f.size(),
            limits.max_bytes
        )));
    }
    let mut buf = Vec::new();
    (&mut f)
        .take(limits.max_bytes as u64 + 1)
        .read_to_end(&mut buf)
        .map_err(|e| fmt_err(format!("3MF part `{name}`: {e}")))?;
    if buf.len() > limits.max_bytes {
        return Err(KernelError::LimitExceeded(format!(
            "3MF part `{name}` exceeds {} bytes",
            limits.max_bytes
        )));
    }
    String::from_utf8(buf)
        .map(Some)
        .map_err(|_| fmt_err(format!("3MF part `{name}` is not UTF-8")))
}

/// Reads a 3MF package: one part per build item (components and item transforms
/// applied), converted to millimetres from the model `unit`. Objects of type `support`
/// or `solidsupport` are skipped.
pub fn read_3mf(data: &[u8], limits: &StlLimits) -> KResult<Vec<MeshPart>> {
    check_size(data, "3MF", limits)?;
    let mut zip = zip::ZipArchive::new(Cursor::new(data))
        .map_err(|e| fmt_err(format!("3MF package is not a ZIP archive: {e}")))?;
    // Partie modèle : relation de type 3dmodel de `_rels/.rels`, sinon le nom usuel.
    let mut model_path = "3D/3dmodel.model".to_string();
    if let Some(rels) = read_zip_entry(&mut zip, "_rels/.rels", limits)? {
        for t in xml_tags(&rels)? {
            if t.name == "Relationship"
                && t.attr("Type").is_some_and(|ty| ty.ends_with("/3dmodel"))
                && let Some(target) = t.attr("Target")
            {
                model_path = target.trim_start_matches('/').to_string();
                break;
            }
        }
    }
    let xml = read_zip_entry(&mut zip, &model_path, limits)?
        .ok_or_else(|| fmt_err(format!("3MF package has no model part `{model_path}`")))?;
    let tags = xml_tags(&xml)?;
    let mut scale = 1.0;
    let mut objects: Vec<(String, Object3mf)> = Vec::new();
    let mut items: Vec<(String, Affine)> = Vec::new();
    let mut cur: Option<(String, Object3mf)> = None;
    let mut budget = Budget::new(limits);
    let num = |t: &Tag, k: &str| -> KResult<f64> {
        t.attr(k)
            .and_then(|v| v.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite())
            .ok_or_else(|| fmt_err(format!("3MF <{}>: bad `{k}`", t.name)))
    };
    for t in &tags {
        match (t.name.as_str(), t.closing) {
            ("model", false) => {
                scale = match t.attr("unit").unwrap_or("millimeter") {
                    "micron" => 0.001,
                    "millimeter" => 1.0,
                    "centimeter" => 10.0,
                    "inch" => 25.4,
                    "foot" => 304.8,
                    "meter" => 1000.0,
                    u => return Err(fmt_err(format!("unknown 3MF unit `{u}`"))),
                };
            }
            ("object", false) => {
                let id = t.attr("id").unwrap_or_default().to_string();
                let o = Object3mf {
                    name: t.attr("name").unwrap_or_default().to_string(),
                    kind: t.attr("type").unwrap_or("model").to_string(),
                    ..Object3mf::default()
                };
                if t.empty {
                    objects.push((id, o));
                } else {
                    cur = Some((id, o));
                }
            }
            ("object", true) => {
                if let Some(o) = cur.take() {
                    objects.push(o);
                }
            }
            ("vertex", false) => {
                let o = &mut cur
                    .as_mut()
                    .ok_or_else(|| fmt_err("3MF vertex outside an object"))?
                    .1;
                if o.positions.len() >= limits.max_triangles.saturating_mul(3) {
                    return Err(KernelError::LimitExceeded("too many 3MF vertices".into()));
                }
                o.positions
                    .push(Point3::new(num(t, "x")?, num(t, "y")?, num(t, "z")?));
            }
            ("triangle", false) => {
                let o = &mut cur
                    .as_mut()
                    .ok_or_else(|| fmt_err("3MF triangle outside an object"))?
                    .1;
                let mut tri = [0u32; 3];
                for (k, key) in ["v1", "v2", "v3"].iter().enumerate() {
                    let v = t
                        .attr(key)
                        .and_then(|v| v.trim().parse::<u32>().ok())
                        .ok_or_else(|| fmt_err(format!("3MF triangle: bad `{key}`")))?;
                    if v as usize >= o.positions.len() {
                        return Err(fmt_err(format!("3MF triangle: vertex {v} out of range")));
                    }
                    tri[k] = v;
                }
                budget.take(1)?;
                o.triangles.push(tri);
            }
            ("component", false) => {
                let o = &mut cur
                    .as_mut()
                    .ok_or_else(|| fmt_err("3MF component outside an object"))?
                    .1;
                o.components.push((
                    t.attr("objectid").unwrap_or_default().to_string(),
                    parse_affine(t.attr("transform"))?,
                ));
            }
            ("item", false) => items.push((
                t.attr("objectid").unwrap_or_default().to_string(),
                parse_affine(t.attr("transform"))?,
            )),
            _ => {}
        }
    }
    let unit: Affine = [
        scale, 0.0, 0.0, 0.0, scale, 0.0, 0.0, 0.0, scale, 0.0, 0.0, 0.0,
    ];
    let mut out = Vec::new();
    for (id, tr) in &items {
        let mut part = MeshPart::default();
        let mut placed = 0usize;
        flatten_3mf(
            &objects,
            id,
            &compose(tr, &unit),
            0,
            &mut part,
            &mut placed,
            limits,
        )?;
        if part.name.is_empty() {
            part.name = objects
                .iter()
                .find(|(i, _)| i == id)
                .map(|(_, o)| o.name.clone())
                .unwrap_or_default();
        }
        if !part.triangles.is_empty() {
            out.push(part);
        }
    }
    Ok(out)
}

fn flatten_3mf(
    objects: &[(String, Object3mf)],
    id: &str,
    tr: &Affine,
    depth: usize,
    out: &mut MeshPart,
    placed: &mut usize,
    limits: &StlLimits,
) -> KResult<()> {
    if depth > MAX_DEPTH {
        return Err(fmt_err("3MF components nested too deeply (cycle?)"));
    }
    let o = objects
        .iter()
        .find(|(i, _)| i == id)
        .map(|(_, o)| o)
        .ok_or_else(|| fmt_err(format!("3MF item refers to unknown object `{id}`")))?;
    if matches!(o.kind.as_str(), "support" | "solidsupport") {
        return Ok(());
    }
    *placed += o.triangles.len();
    if *placed > limits.max_triangles {
        return Err(KernelError::LimitExceeded(format!(
            "more than {} placed triangles",
            limits.max_triangles
        )));
    }
    let base = out.positions.len() as u32;
    out.positions
        .extend(o.positions.iter().map(|p| apply(tr, *p)));
    out.triangles.extend(
        o.triangles
            .iter()
            .map(|t| [t[0] + base, t[1] + base, t[2] + base]),
    );
    for (cid, ct) in &o.components {
        flatten_3mf(
            objects,
            cid,
            &compose(ct, tr),
            depth + 1,
            out,
            placed,
            limits,
        )?;
    }
    Ok(())
}

// ----------------------------------------------------------------------------- glTF

/// Reads a binary glTF 2.0 file (`.glb`): see [`read_gltf`]. Buffers other than the
/// embedded binary chunk must be `data:` URIs.
pub fn read_glb(data: &[u8], limits: &StlLimits) -> KResult<Vec<MeshPart>> {
    read_gltf(
        data,
        &mut |uri| {
            Err(fmt_err(format!(
                "external glTF buffer `{uri}` cannot be resolved"
            )))
        },
        limits,
    )
}

/// Reads glTF 2.0, binary (`.glb`) or JSON (`.gltf`): one part per mesh instance of the
/// default scene (node transforms applied), triangle primitives only (`POSITION` as
/// `FLOAT` `VEC3`, optional `UNSIGNED_BYTE` / `SHORT` / `INT` indices). glTF lengths are
/// metres; parts are returned in millimetres. Buffers are the GLB binary chunk, `data:`
/// base64 URIs, or what `resolve` returns for any other URI (relative file).
pub fn read_gltf(
    data: &[u8],
    resolve: &mut dyn FnMut(&str) -> KResult<Vec<u8>>,
    limits: &StlLimits,
) -> KResult<Vec<MeshPart>> {
    check_size(data, "glTF", limits)?;
    let (json_bytes, bin) = if data.starts_with(b"glTF") {
        split_glb(data)?
    } else {
        (data, None)
    };
    let doc: serde_json::Value =
        serde_json::from_slice(json_bytes).map_err(|e| fmt_err(format!("glTF JSON: {e}")))?;
    // Tampons.
    let mut buffers: Vec<Vec<u8>> = Vec::new();
    let mut total = 0usize;
    for (i, b) in arr(&doc, "buffers").iter().enumerate() {
        let bytes = match b.get("uri").and_then(|u| u.as_str()) {
            None => match (i, bin) {
                (0, Some(chunk)) => chunk.to_vec(),
                _ => return Err(fmt_err(format!("glTF buffer {i} has no data"))),
            },
            Some(uri) if uri.starts_with("data:") => {
                let (_, b64) = uri
                    .split_once(";base64,")
                    .ok_or_else(|| fmt_err("glTF data URI is not base64"))?;
                base64_decode(b64)?
            }
            Some(uri) => resolve(uri)?,
        };
        total = total.saturating_add(bytes.len());
        if total > limits.max_bytes {
            return Err(KernelError::LimitExceeded("glTF buffers too large".into()));
        }
        buffers.push(bytes);
    }
    let ctx = Gltf { doc: &doc, buffers };
    let mut out = Vec::new();
    let mut budget = Budget::new(limits);
    const MM_PER_M: f64 = 1000.0;
    let root = scale_matrix(MM_PER_M);
    let scenes = arr(&doc, "scenes");
    let roots: Vec<usize> = if scenes.is_empty() {
        // Pas de scène : chaque maillage une fois, sans transformation.
        for m in 0..arr(&doc, "meshes").len() {
            ctx.mesh_part(m, &root, String::new(), &mut budget, &mut out)?;
        }
        return Ok(out);
    } else {
        let s = doc.get("scene").and_then(|v| v.as_u64()).unwrap_or(0) as usize;
        let scene = scenes
            .get(s)
            .ok_or_else(|| fmt_err(format!("glTF scene {s} does not exist")))?;
        arr(scene, "nodes")
            .iter()
            .map(|n| n.as_u64().map(|n| n as usize))
            .collect::<Option<_>>()
            .ok_or_else(|| fmt_err("glTF scene: bad node index"))?
    };
    for n in roots {
        ctx.node(n, &root, 0, &mut budget, &mut out)?;
    }
    Ok(out)
}

fn split_glb(data: &[u8]) -> KResult<(&[u8], Option<&[u8]>)> {
    let u32_at = |o: usize| -> KResult<usize> {
        data.get(o..o + 4)
            .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
            .ok_or_else(|| fmt_err("GLB truncated"))
    };
    if u32_at(4)? != 2 {
        return Err(fmt_err("only glTF 2.0 binary files are supported"));
    }
    let total = u32_at(8)?.min(data.len());
    let mut o = 12;
    let (mut json, mut bin) = (None, None);
    while o + 8 <= total {
        let len = u32_at(o)?;
        let kind = u32_at(o + 4)?;
        let body = data
            .get(o + 8..(o + 8).saturating_add(len))
            .ok_or_else(|| fmt_err("GLB chunk truncated"))?;
        match kind {
            0x4E4F_534A if json.is_none() => json = Some(body),
            0x004E_4942 if bin.is_none() => bin = Some(body),
            _ => {}
        }
        o = o + 8 + len.next_multiple_of(4);
    }
    Ok((json.ok_or_else(|| fmt_err("GLB has no JSON chunk"))?, bin))
}

fn base64_decode(s: &str) -> KResult<Vec<u8>> {
    let val = |c: u8| -> Option<u32> {
        Some(match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' | b'-' => 62,
            b'/' | b'_' => 63,
            _ => return None,
        } as u32)
    };
    let mut out = Vec::with_capacity(s.len() / 4 * 3);
    let (mut acc, mut bits) = (0u32, 0u32);
    for &c in s.as_bytes() {
        if c == b'=' || c.is_ascii_whitespace() {
            continue;
        }
        let v = val(c).ok_or_else(|| fmt_err("bad base64 in glTF data URI"))?;
        acc = (acc << 6) | v;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
            acc &= (1 << bits) - 1;
        }
    }
    Ok(out)
}

fn arr<'a>(v: &'a serde_json::Value, k: &str) -> &'a [serde_json::Value] {
    v.get(k)
        .and_then(|a| a.as_array())
        .map(Vec::as_slice)
        .unwrap_or(&[])
}

/// Column-major 4×4 matrix.
type Mat4 = [f64; 16];

fn scale_matrix(s: f64) -> Mat4 {
    let mut m = [0.0; 16];
    m[0] = s;
    m[5] = s;
    m[10] = s;
    m[15] = 1.0;
    m
}

fn mul(a: &Mat4, b: &Mat4) -> Mat4 {
    let mut o = [0.0; 16];
    for c in 0..4 {
        for r in 0..4 {
            o[c * 4 + r] = (0..4).map(|k| a[k * 4 + r] * b[c * 4 + k]).sum();
        }
    }
    o
}

fn transform(m: &Mat4, p: [f64; 3]) -> Point3 {
    Point3::new(
        m[0] * p[0] + m[4] * p[1] + m[8] * p[2] + m[12],
        m[1] * p[0] + m[5] * p[1] + m[9] * p[2] + m[13],
        m[2] * p[0] + m[6] * p[1] + m[10] * p[2] + m[14],
    )
}

fn nums<const N: usize>(v: Option<&serde_json::Value>) -> KResult<Option<[f64; N]>> {
    let Some(v) = v else { return Ok(None) };
    let a: Vec<f64> = v
        .as_array()
        .ok_or_else(|| fmt_err("glTF: expected a number array"))?
        .iter()
        .map(|x| x.as_f64().filter(|f| f.is_finite()))
        .collect::<Option<_>>()
        .ok_or_else(|| fmt_err("glTF: bad number"))?;
    a.try_into()
        .map(Some)
        .map_err(|_| fmt_err(format!("glTF: expected {N} numbers")))
}

fn node_matrix(n: &serde_json::Value) -> KResult<Mat4> {
    if let Some(m) = nums::<16>(n.get("matrix"))? {
        return Ok(m);
    }
    let t = nums::<3>(n.get("translation"))?.unwrap_or([0.0; 3]);
    let [x, y, z, w] = nums::<4>(n.get("rotation"))?.unwrap_or([0.0, 0.0, 0.0, 1.0]);
    let s = nums::<3>(n.get("scale"))?.unwrap_or([1.0; 3]);
    let r = [
        1.0 - 2.0 * (y * y + z * z),
        2.0 * (x * y + z * w),
        2.0 * (x * z - y * w),
        2.0 * (x * y - z * w),
        1.0 - 2.0 * (x * x + z * z),
        2.0 * (y * z + x * w),
        2.0 * (x * z + y * w),
        2.0 * (y * z - x * w),
        1.0 - 2.0 * (x * x + y * y),
    ];
    let mut m = [0.0; 16];
    for c in 0..3 {
        for row in 0..3 {
            m[c * 4 + row] = r[c * 3 + row] * s[c];
        }
    }
    m[12] = t[0];
    m[13] = t[1];
    m[14] = t[2];
    m[15] = 1.0;
    Ok(m)
}

struct Gltf<'a> {
    doc: &'a serde_json::Value,
    buffers: Vec<Vec<u8>>,
}

impl Gltf<'_> {
    fn node(
        &self,
        i: usize,
        parent: &Mat4,
        depth: usize,
        budget: &mut Budget,
        out: &mut Vec<MeshPart>,
    ) -> KResult<()> {
        if depth > MAX_DEPTH {
            return Err(fmt_err("glTF nodes nested too deeply (cycle?)"));
        }
        let n = arr(self.doc, "nodes")
            .get(i)
            .ok_or_else(|| fmt_err(format!("glTF node {i} does not exist")))?;
        let m = mul(parent, &node_matrix(n)?);
        if let Some(mesh) = n.get("mesh").and_then(|v| v.as_u64()) {
            let name = n
                .get("name")
                .and_then(|v| v.as_str())
                .unwrap_or_default()
                .to_string();
            self.mesh_part(mesh as usize, &m, name, budget, out)?;
        }
        for c in arr(n, "children") {
            let c = c.as_u64().ok_or_else(|| fmt_err("glTF: bad child index"))?;
            self.node(c as usize, &m, depth + 1, budget, out)?;
        }
        Ok(())
    }

    fn mesh_part(
        &self,
        i: usize,
        m: &Mat4,
        name: String,
        budget: &mut Budget,
        out: &mut Vec<MeshPart>,
    ) -> KResult<()> {
        let mesh = arr(self.doc, "meshes")
            .get(i)
            .ok_or_else(|| fmt_err(format!("glTF mesh {i} does not exist")))?;
        let name = if name.is_empty() {
            mesh.get("name")
                .and_then(|v| v.as_str())
                .map(String::from)
                .unwrap_or_else(|| format!("mesh{i}"))
        } else {
            name
        };
        let mut part = MeshPart {
            name,
            ..MeshPart::default()
        };
        for p in arr(mesh, "primitives") {
            if p.get("mode").and_then(|v| v.as_u64()).unwrap_or(4) != 4 {
                continue;
            }
            let pos = p
                .get("attributes")
                .and_then(|a| a.get("POSITION"))
                .and_then(|v| v.as_u64())
                .ok_or_else(|| fmt_err("glTF primitive without POSITION"))?;
            let verts = self.accessor(pos as usize, Some(3))?;
            let base = part.positions.len() as u32;
            for v in verts.as_chunks::<3>().0 {
                let q = transform(m, [v[0], v[1], v[2]]);
                if !finite(q) {
                    return Err(fmt_err("glTF: non-finite vertex"));
                }
                part.positions.push(q);
            }
            let count = (verts.len() / 3) as u32;
            let idx: Vec<u32> = match p.get("indices").and_then(|v| v.as_u64()) {
                Some(a) => self
                    .accessor(a as usize, Some(1))?
                    .into_iter()
                    .map(|f| f as u32)
                    .collect(),
                None => (0..count).collect(),
            };
            budget.take(idx.len() / 3)?;
            for t in idx.as_chunks::<3>().0 {
                if t.iter().any(|&k| k >= count) {
                    return Err(fmt_err("glTF index out of range"));
                }
                part.triangles.push([t[0] + base, t[1] + base, t[2] + base]);
            }
        }
        // Une matrice de déterminant négatif retourne les triangles.
        let det = m[0] * (m[5] * m[10] - m[9] * m[6]) - m[4] * (m[1] * m[10] - m[9] * m[2])
            + m[8] * (m[1] * m[6] - m[5] * m[2]);
        if det < 0.0 {
            for t in &mut part.triangles {
                t.swap(1, 2);
            }
        }
        if !part.triangles.is_empty() {
            out.push(part);
        }
        Ok(())
    }

    /// Values of an accessor as `f64` (`components` checks the element size).
    fn accessor(&self, i: usize, components: Option<usize>) -> KResult<Vec<f64>> {
        let a = arr(self.doc, "accessors")
            .get(i)
            .ok_or_else(|| fmt_err(format!("glTF accessor {i} does not exist")))?;
        if a.get("sparse").is_some() {
            return Err(fmt_err("sparse glTF accessors are not supported"));
        }
        let n = match a.get("type").and_then(|v| v.as_str()) {
            Some("SCALAR") => 1,
            Some("VEC3") => 3,
            t => {
                return Err(fmt_err(format!(
                    "glTF accessor type {t:?} not supported here"
                )));
            }
        };
        if components.is_some_and(|c| c != n) {
            return Err(fmt_err("glTF accessor has the wrong type"));
        }
        let ct = a.get("componentType").and_then(|v| v.as_u64()).unwrap_or(0);
        let size = match ct {
            5121 => 1,
            5123 => 2,
            5125 | 5126 => 4,
            _ => return Err(fmt_err(format!("glTF component type {ct} not supported"))),
        };
        if n == 3 && ct != 5126 {
            return Err(fmt_err("glTF positions must be FLOAT"));
        }
        let count = a.get("count").and_then(|v| v.as_u64()).unwrap_or(0) as usize;
        let Some(bv) = a.get("bufferView").and_then(|v| v.as_u64()) else {
            return Err(fmt_err(
                "glTF accessors without a buffer view are not supported",
            ));
        };
        let view = arr(self.doc, "bufferViews")
            .get(bv as usize)
            .ok_or_else(|| fmt_err("glTF buffer view does not exist"))?;
        let get = |v: &serde_json::Value, k: &str| {
            v.get(k).and_then(|x| x.as_u64()).unwrap_or(0) as usize
        };
        let buf = self
            .buffers
            .get(get(view, "buffer"))
            .ok_or_else(|| fmt_err("glTF buffer does not exist"))?;
        let start = get(view, "byteOffset").saturating_add(get(a, "byteOffset"));
        let elem = size * n;
        let stride = match get(view, "byteStride") {
            0 => elem,
            s => s,
        };
        let view_end = get(view, "byteOffset").saturating_add(get(view, "byteLength"));
        if count > 0 {
            let last = start
                .checked_add(
                    (count - 1)
                        .checked_mul(stride)
                        .ok_or_else(|| fmt_err("glTF overflow"))?,
                )
                .and_then(|x| x.checked_add(elem))
                .ok_or_else(|| fmt_err("glTF overflow"))?;
            if last > view_end || last > buf.len() {
                return Err(fmt_err("glTF accessor runs past its buffer"));
            }
        }
        let mut out = Vec::with_capacity(count * n);
        for k in 0..count {
            let o = start + k * stride;
            for c in 0..n {
                let b = &buf[o + c * size..o + (c + 1) * size];
                out.push(match ct {
                    5121 => f64::from(b[0]),
                    5123 => f64::from(u16::from_le_bytes([b[0], b[1]])),
                    5125 => f64::from(u32::from_le_bytes([b[0], b[1], b[2], b[3]])),
                    _ => f64::from(f32::from_le_bytes([b[0], b[1], b[2], b[3]])),
                });
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{GlbOptions, write_3mf, write_glb, write_obj};
    use crate::mesh::tests::box_mesh;
    use proptest::prelude::*;

    fn volume(p: &MeshPart) -> f64 {
        p.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| p.positions[i as usize]);
                (a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                    + a.z * (b.x * c.y - b.y * c.x))
                    / 6.0
            })
            .sum()
    }

    #[test]
    fn obj_roundtrip_and_polygons() {
        let m = box_mesh(2.0, 3.0, 4.0);
        let mut buf = Vec::new();
        write_obj(&m, "boite", &mut buf).expect("write");
        let parts = read_obj(&buf, &StlLimits::default()).expect("read");
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].name, "boite");
        assert_eq!(parts[0].triangles.len(), 12);
        assert!((volume(&parts[0]) - 24.0).abs() < 1e-9);
        // Quadrilatère, indices négatifs, deux objets.
        let src =
            "o A\nv 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nf -4 -3 -2 -1\no B\nv 0 0 1\nf 1/1 2//2 5\n";
        let parts = read_obj(src.as_bytes(), &StlLimits::default()).expect("read");
        assert_eq!(parts.len(), 2);
        assert_eq!(parts[0].triangles.len(), 2);
        assert_eq!(parts[1].positions.len(), 3);
        assert!(read_obj(b"v 0 0 0\nf 1 2 3\n", &StlLimits::default()).is_err());
        let tiny = StlLimits {
            max_bytes: 1 << 20,
            max_triangles: 1,
        };
        assert!(matches!(
            read_obj(src.as_bytes(), &tiny),
            Err(KernelError::LimitExceeded(_))
        ));
    }

    #[test]
    fn threemf_roundtrip_units_and_components() {
        let m = box_mesh(2.0, 3.0, 4.0);
        let mut cur = Cursor::new(Vec::new());
        write_3mf(&m, "a <box>", &mut cur).expect("write");
        let parts = read_3mf(&cur.into_inner(), &StlLimits::default()).expect("read");
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].name, "a <box>");
        assert!((volume(&parts[0]) - 24.0).abs() < 1e-9);
        // Unité centimètre, composant décalé, objet de support ignoré.
        let xml = r#"<?xml version="1.0"?>
<model unit="centimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">
 <resources>
  <object id="1" type="model"><mesh><vertices>
   <vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/><vertex x="0" y="1" z="0"/><vertex x="0" y="0" z="1"/>
  </vertices><triangles>
   <triangle v1="0" v2="2" v3="1"/><triangle v1="0" v2="1" v3="3"/><triangle v1="0" v2="3" v3="2"/><triangle v1="1" v2="2" v3="3"/>
  </triangles></mesh></object>
  <object id="2" name="Asm"><components><component objectid="1" transform="1 0 0 0 1 0 0 0 1 5 0 0"/></components></object>
  <object id="3" type="support"><mesh><vertices/><triangles/></mesh></object>
 </resources>
 <build><item objectid="2"/><item objectid="3"/></build>
</model>"#;
        let mut cur = Cursor::new(Vec::new());
        {
            let mut z = zip::ZipWriter::new(&mut cur);
            z.start_file("3D/3dmodel.model", zip::write::SimpleFileOptions::default())
                .expect("zip");
            std::io::Write::write_all(&mut z, xml.as_bytes()).expect("write");
            z.finish().expect("finish");
        }
        let parts = read_3mf(&cur.into_inner(), &StlLimits::default()).expect("read");
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].name, "Asm");
        assert!(
            (volume(&parts[0]) - 1000.0 / 6.0).abs() < 1e-6,
            "{}",
            volume(&parts[0])
        );
        assert!((parts[0].positions[0].x - 50.0).abs() < 1e-12);
    }

    #[test]
    fn glb_roundtrip_in_millimetres() {
        let m = box_mesh(2.0, 3.0, 4.0);
        let mut buf = Vec::new();
        write_glb(&m, "boite", &GlbOptions::default(), &mut buf).expect("write");
        let parts = read_glb(&buf, &StlLimits::default()).expect("read");
        assert_eq!(parts.len(), 1);
        // Le glb est écrit en mètres (échelle 0,001) : relu en millimètres.
        assert!(
            (volume(&parts[0]) - 24.0).abs() < 1e-4,
            "{}",
            volume(&parts[0])
        );
        // Variante JSON avec tampon en URI data: (un triangle, sans indices).
        let mut bin = Vec::new();
        for v in [0f32, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0] {
            bin.extend_from_slice(&v.to_le_bytes());
        }
        let b64 = {
            const T: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
            let mut s = String::new();
            for c in bin.chunks(3) {
                let n = (u32::from(c[0]) << 16)
                    | (u32::from(*c.get(1).unwrap_or(&0)) << 8)
                    | u32::from(*c.get(2).unwrap_or(&0));
                for k in 0..4 {
                    if k <= c.len() {
                        s.push(T[((n >> (18 - 6 * k)) & 63) as usize] as char);
                    } else {
                        s.push('=');
                    }
                }
            }
            s
        };
        let gltf = serde_json::json!({
            "asset": {"version": "2.0"},
            "buffers": [{"byteLength": 36, "uri": format!("data:application/octet-stream;base64,{b64}")}],
            "bufferViews": [{"buffer": 0, "byteLength": 36}],
            "accessors": [{"bufferView": 0, "componentType": 5126, "count": 3, "type": "VEC3"}],
            "meshes": [{"name": "tri", "primitives": [{"attributes": {"POSITION": 0}}]}],
            "nodes": [{"mesh": 0, "translation": [0.001, 0.0, 0.0]}],
            "scenes": [{"nodes": [0]}]
        });
        let parts = read_gltf(
            gltf.to_string().as_bytes(),
            &mut |_| Err(fmt_err("no")),
            &StlLimits::default(),
        )
        .expect("read");
        assert_eq!(parts[0].name, "tri");
        assert!((parts[0].positions[1].x - 1001.0).abs() < 1e-9);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]
        #[test]
        fn readers_never_panic(data in proptest::collection::vec(any::<u8>(), 0..512)) {
            let l = StlLimits::default();
            let _ = read_obj(&data, &l);
            let _ = read_3mf(&data, &l);
            let _ = read_glb(&data, &l);
            let mut glb = b"glTF\x02\0\0\0".to_vec();
            glb.extend_from_slice(&data);
            let _ = read_glb(&glb, &l);
            let _ = xml_tags(&String::from_utf8_lossy(&data));
        }
    }
}
