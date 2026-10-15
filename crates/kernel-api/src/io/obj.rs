//! Wavefront OBJ writer (positions, per-triangle normals, one group per named face).

use crate::error::KResult;
use crate::mesh::Mesh;
use std::io::Write;

/// Writes the mesh as OBJ text. Each named face becomes a group `g <name>` (characters
/// outside `[A-Za-z0-9_.:\-\[\]()/]` are replaced by `_`); each triangle references a
/// facet normal (`f v//vn`).
pub fn write_obj<W: Write>(mesh: &Mesh, object_name: &str, mut w: W) -> KResult<()> {
    let clean = |s: &str| -> String {
        s.chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || "_.:-[]()/".contains(c) {
                    c
                } else {
                    '_'
                }
            })
            .collect()
    };
    writeln!(w, "# Gustave OBJ export")?;
    writeln!(w, "o {}", clean(object_name))?;
    for p in &mesh.positions {
        writeln!(w, "v {} {} {}", p.x, p.y, p.z)?;
    }
    for n in &mesh.normals {
        writeln!(w, "vn {} {} {}", n.x, n.y, n.z)?;
    }
    // Group triangles by face, preserving face table order.
    let mut by_face: Vec<Vec<usize>> = vec![Vec::new(); mesh.faces.len().max(1)];
    for (i, &f) in mesh.face_ids.iter().enumerate() {
        if let Some(list) = by_face.get_mut(f as usize) {
            list.push(i);
        }
    }
    for (f, tris) in by_face.iter().enumerate() {
        if tris.is_empty() {
            continue;
        }
        let name = mesh
            .faces
            .get(f)
            .map(|id| id.to_string())
            .unwrap_or_else(|| format!("face{f}"));
        writeln!(w, "g {}", clean(&name))?;
        for &i in tris {
            let t = mesh.triangles[i];
            let n = i + 1;
            writeln!(
                w,
                "f {}//{n} {}//{n} {}//{n}",
                t[0] + 1,
                t[1] + 1,
                t[2] + 1
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::tests::box_mesh;

    #[test]
    fn counts() {
        let m = box_mesh(1.0, 1.0, 1.0);
        let mut buf = Vec::new();
        write_obj(&m, "box", &mut buf).expect("write");
        let s = String::from_utf8(buf).expect("utf8");
        assert_eq!(s.lines().filter(|l| l.starts_with("v ")).count(), 8);
        assert_eq!(s.lines().filter(|l| l.starts_with("f ")).count(), 12);
    }
}
