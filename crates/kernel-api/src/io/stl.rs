//! STL reader and writers.
//!
//! Binary layout: 80-byte header, `u32` triangle count, then 50 bytes per triangle
//! (normal and three vertices as little-endian `f32`, then a `u16` attribute count).

use crate::error::{KResult, KernelError};
use crate::mesh::Mesh;
use crate::naming::{FaceRole, TopoId};
use gustave_math::Point3;
use std::io::Write;

/// Writes a binary STL.
pub fn write_stl_binary<W: Write>(mesh: &Mesh, mut w: W) -> KResult<()> {
    let n = u32::try_from(mesh.triangle_count())
        .map_err(|_| KernelError::LimitExceeded("too many triangles for STL".into()))?;
    let mut header = [0u8; 80];
    let text = b"Gustave binary STL";
    header[..text.len()].copy_from_slice(text);
    w.write_all(&header)?;
    w.write_all(&n.to_le_bytes())?;
    let mut buf = Vec::with_capacity(50);
    for i in 0..mesh.triangle_count() {
        buf.clear();
        let nrm = mesh.normals.get(i).copied().unwrap_or_default();
        for v in [nrm.x, nrm.y, nrm.z] {
            buf.extend_from_slice(&(v as f32).to_le_bytes());
        }
        for p in mesh.triangle(i) {
            for v in [p.x, p.y, p.z] {
                buf.extend_from_slice(&(v as f32).to_le_bytes());
            }
        }
        buf.extend_from_slice(&0u16.to_le_bytes());
        w.write_all(&buf)?;
    }
    Ok(())
}

/// Writes an ASCII STL with the given solid name (whitespace is replaced by `_`).
pub fn write_stl_ascii<W: Write>(mesh: &Mesh, name: &str, mut w: W) -> KResult<()> {
    let name: String = name
        .chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect();
    writeln!(w, "solid {name}")?;
    for i in 0..mesh.triangle_count() {
        let n = mesh.normals.get(i).copied().unwrap_or_default();
        writeln!(w, "  facet normal {:e} {:e} {:e}", n.x, n.y, n.z)?;
        writeln!(w, "    outer loop")?;
        for p in mesh.triangle(i) {
            writeln!(w, "      vertex {:e} {:e} {:e}", p.x, p.y, p.z)?;
        }
        writeln!(w, "    endloop")?;
        writeln!(w, "  endfacet")?;
    }
    writeln!(w, "endsolid {name}")?;
    Ok(())
}

/// Resource limits for [`read_stl`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StlLimits {
    /// Maximum input size in bytes.
    pub max_bytes: usize,
    /// Maximum number of triangles.
    pub max_triangles: usize,
}

impl Default for StlLimits {
    fn default() -> Self {
        Self {
            max_bytes: 512 * 1024 * 1024,
            max_triangles: 10_000_000,
        }
    }
}

/// Reads a binary or ASCII STL. Identical vertices are merged; normals are recomputed
/// from the vertices. All triangles get the face name `feature/imported[0]`.
pub fn read_stl(data: &[u8], feature: &str, limits: &StlLimits) -> KResult<Mesh> {
    if data.len() > limits.max_bytes {
        return Err(KernelError::LimitExceeded(format!(
            "STL is {} bytes, limit is {}",
            data.len(),
            limits.max_bytes
        )));
    }
    let tris = if is_binary(data) {
        read_binary(data, limits)?
    } else {
        read_ascii(data, limits)?
    };
    let mut positions = Vec::with_capacity(tris.len() * 3);
    let mut triangles = Vec::with_capacity(tris.len());
    for t in &tris {
        let base = positions.len() as u32;
        positions.extend_from_slice(t);
        triangles.push([base, base + 1, base + 2]);
    }
    let face_ids = vec![0; triangles.len()];
    let mut mesh = Mesh::new(
        positions,
        triangles,
        face_ids,
        vec![TopoId::new(feature, FaceRole::Imported { index: 0 })],
    )?;
    mesh.merge_vertices(0.0);
    Ok(mesh)
}

fn is_binary(data: &[u8]) -> bool {
    if data.len() >= 84 {
        let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as u64;
        if 84 + 50 * n == data.len() as u64 {
            return true;
        }
    }
    let head = data.iter().skip_while(|b| b.is_ascii_whitespace()).take(5);
    !head.eq(b"solid".iter())
}

fn f32_at(d: &[u8], o: usize) -> f64 {
    f32::from_le_bytes([d[o], d[o + 1], d[o + 2], d[o + 3]]) as f64
}

fn read_binary(data: &[u8], limits: &StlLimits) -> KResult<Vec<[Point3; 3]>> {
    if data.len() < 84 {
        return Err(KernelError::Format(
            "binary STL shorter than its header".into(),
        ));
    }
    let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize;
    if n > limits.max_triangles {
        return Err(KernelError::LimitExceeded(format!(
            "{n} triangles, limit is {}",
            limits.max_triangles
        )));
    }
    let need = n
        .checked_mul(50)
        .and_then(|b| b.checked_add(84))
        .ok_or_else(|| KernelError::Format("triangle count overflow".into()))?;
    if data.len() < need {
        return Err(KernelError::Format(format!(
            "binary STL truncated: {} bytes, {need} expected",
            data.len()
        )));
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let o = 84 + 50 * i + 12;
        let mut t = [Point3::ORIGIN; 3];
        for (k, p) in t.iter_mut().enumerate() {
            let b = o + 12 * k;
            *p = Point3::new(f32_at(data, b), f32_at(data, b + 4), f32_at(data, b + 8));
            if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
                return Err(KernelError::Format(format!(
                    "non-finite vertex in triangle {i}"
                )));
            }
        }
        out.push(t);
    }
    Ok(out)
}

fn read_ascii(data: &[u8], limits: &StlLimits) -> KResult<Vec<[Point3; 3]>> {
    let text = std::str::from_utf8(data)
        .map_err(|_| KernelError::Format("ASCII STL is not valid UTF-8".into()))?;
    let mut out = Vec::new();
    let mut cur: Vec<Point3> = Vec::with_capacity(3);
    let mut in_loop = false;
    for (ln, line) in text.lines().enumerate() {
        let mut it = line.split_whitespace();
        let Some(kw) = it.next() else { continue };
        match kw {
            "solid" | "endsolid" | "facet" | "endfacet" => {}
            "outer" => {
                in_loop = true;
                cur.clear();
            }
            "vertex" => {
                if !in_loop {
                    return Err(KernelError::Format(format!(
                        "line {}: vertex outside a loop",
                        ln + 1
                    )));
                }
                let mut c = [0.0f64; 3];
                for v in &mut c {
                    *v = it
                        .next()
                        .and_then(|s| s.parse::<f64>().ok())
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| {
                            KernelError::Format(format!("line {}: bad vertex", ln + 1))
                        })?;
                }
                if cur.len() >= 3 {
                    return Err(KernelError::Format(format!(
                        "line {}: more than 3 vertices in a facet",
                        ln + 1
                    )));
                }
                cur.push(Point3::new(c[0], c[1], c[2]));
            }
            "endloop" => {
                if cur.len() != 3 {
                    return Err(KernelError::Format(format!(
                        "line {}: facet with {} vertices",
                        ln + 1,
                        cur.len()
                    )));
                }
                if out.len() >= limits.max_triangles {
                    return Err(KernelError::LimitExceeded(format!(
                        "more than {} triangles",
                        limits.max_triangles
                    )));
                }
                out.push([cur[0], cur[1], cur[2]]);
                in_loop = false;
            }
            other => {
                return Err(KernelError::Format(format!(
                    "line {}: unexpected keyword `{}`",
                    ln + 1,
                    other.chars().take(32).collect::<String>()
                )));
            }
        }
    }
    if in_loop {
        return Err(KernelError::Format("unterminated facet".into()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::tests::box_mesh;

    #[test]
    fn binary_roundtrip() {
        let m = box_mesh(1.0, 2.0, 3.0);
        let mut buf = Vec::new();
        write_stl_binary(&m, &mut buf).expect("write");
        assert_eq!(buf.len(), 84 + 50 * 12);
        let r = read_stl(&buf, "imp", &StlLimits::default()).expect("read");
        assert_eq!(r.triangle_count(), 12);
        assert_eq!(r.vertex_count(), 8);
        assert!(r.is_closed());
        assert!((r.volume() - 6.0).abs() < 1e-5);
    }

    #[test]
    fn ascii_roundtrip() {
        let m = box_mesh(1.0, 2.0, 3.0);
        let mut buf = Vec::new();
        write_stl_ascii(&m, "my part", &mut buf).expect("write");
        let r = read_stl(&buf, "imp", &StlLimits::default()).expect("read");
        assert_eq!(r.vertex_count(), 8);
        assert!((r.volume() - 6.0).abs() < 1e-12);
    }

    #[test]
    fn garbage_never_panics() {
        let limits = StlLimits::default();
        for data in [
            &b""[..],
            b"solid",
            b"solid x\nfacet normal 0 0 0\nouter loop\nvertex 1 2\n",
            b"solid x\nvertex 1 2 3\n",
            b"solid x\nouter loop\nvertex 1 2 nan\nendloop\n",
            &[0xffu8; 83][..],
            &[0u8; 100][..],
        ] {
            let _ = read_stl(data, "x", &limits);
        }
        let mut huge = vec![0u8; 84];
        huge[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(read_stl(&huge, "x", &limits).is_err());
        let small = StlLimits {
            max_bytes: 10,
            max_triangles: 1,
        };
        assert!(matches!(
            read_stl(&[0u8; 100], "x", &small),
            Err(KernelError::LimitExceeded(_))
        ));
    }
}
