//! glTF 2.0 binary container (`.glb`) writer.
//!
//! Minimal and self-contained: one scene, one node, one mesh with one triangle
//! primitive (`POSITION`, `NORMAL`, `u32` indices) in a single binary buffer. Layout
//! follows the glTF 2.0 specification: 12-byte header, a JSON chunk padded with spaces
//! and a BIN chunk padded with zeros, both 4-byte aligned.

use crate::error::{KResult, KernelError};
use crate::mesh::Mesh;
use serde_json::json;
use std::io::Write;

/// Options for [`write_glb`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GlbOptions {
    /// glTF lengths are metres: when `true` (default), the node is scaled by `0.001` so
    /// that millimetre models appear at their real size.
    pub millimetres_to_metres: bool,
}

impl Default for GlbOptions {
    fn default() -> Self {
        Self {
            millimetres_to_metres: true,
        }
    }
}

const ARRAY_BUFFER: u32 = 34962;
const ELEMENT_ARRAY_BUFFER: u32 = 34963;
const FLOAT: u32 = 5126;
const UNSIGNED_INT: u32 = 5125;

/// Writes the mesh as a binary glTF 2.0 file.
pub fn write_glb<W: Write>(mesh: &Mesh, name: &str, opts: &GlbOptions, mut w: W) -> KResult<()> {
    let rb = mesh.render_buffers();
    let nv = rb.positions.len();
    let ni = rb.indices.len();
    let mut bin: Vec<u8> = Vec::with_capacity(nv * 24 + ni * 4);
    let (mut min, mut max) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
    for p in &rb.positions {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
            bin.extend_from_slice(&p[k].to_le_bytes());
        }
    }
    if nv == 0 {
        min = [0.0; 3];
        max = [0.0; 3];
    }
    let pos_len = bin.len();
    for n in &rb.normals {
        for v in n {
            bin.extend_from_slice(&v.to_le_bytes());
        }
    }
    let nrm_len = bin.len() - pos_len;
    for i in &rb.indices {
        bin.extend_from_slice(&i.to_le_bytes());
    }
    let idx_len = bin.len() - pos_len - nrm_len;
    while !bin.len().is_multiple_of(4) {
        bin.push(0);
    }
    let mut node = json!({ "mesh": 0, "name": name });
    if opts.millimetres_to_metres {
        node["scale"] = json!([0.001, 0.001, 0.001]);
    }
    let doc = json!({
        "asset": { "version": "2.0", "generator": "Gustave kernel-api" },
        "scene": 0,
        "scenes": [ { "nodes": [0] } ],
        "nodes": [ node ],
        "meshes": [ {
            "name": name,
            "primitives": [ {
                "attributes": { "POSITION": 0, "NORMAL": 1 },
                "indices": 2,
                "mode": 4
            } ]
        } ],
        "buffers": [ { "byteLength": bin.len() } ],
        "bufferViews": [
            { "buffer": 0, "byteOffset": 0, "byteLength": pos_len, "target": ARRAY_BUFFER },
            { "buffer": 0, "byteOffset": pos_len, "byteLength": nrm_len, "target": ARRAY_BUFFER },
            { "buffer": 0, "byteOffset": pos_len + nrm_len, "byteLength": idx_len,
              "target": ELEMENT_ARRAY_BUFFER }
        ],
        "accessors": [
            { "bufferView": 0, "componentType": FLOAT, "count": nv, "type": "VEC3",
              "min": min, "max": max },
            { "bufferView": 1, "componentType": FLOAT, "count": nv, "type": "VEC3" },
            { "bufferView": 2, "componentType": UNSIGNED_INT, "count": ni, "type": "SCALAR" }
        ]
    });
    let mut js = serde_json::to_vec(&doc).map_err(|e| KernelError::Format(e.to_string()))?;
    while js.len() % 4 != 0 {
        js.push(b' ');
    }
    let total = 12 + 8 + js.len() + 8 + bin.len();
    let total = u32::try_from(total)
        .map_err(|_| KernelError::LimitExceeded("glb larger than 4 GiB".into()))?;
    w.write_all(b"glTF")?;
    w.write_all(&2u32.to_le_bytes())?;
    w.write_all(&total.to_le_bytes())?;
    w.write_all(&(js.len() as u32).to_le_bytes())?;
    w.write_all(b"JSON")?;
    w.write_all(&js)?;
    w.write_all(&(bin.len() as u32).to_le_bytes())?;
    w.write_all(b"BIN\0")?;
    w.write_all(&bin)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::tests::box_mesh;

    #[test]
    fn header_and_chunks() {
        let m = box_mesh(1.0, 1.0, 1.0);
        let mut buf = Vec::new();
        write_glb(&m, "box", &GlbOptions::default(), &mut buf).expect("write");
        assert_eq!(&buf[0..4], b"glTF");
        let total = u32::from_le_bytes([buf[8], buf[9], buf[10], buf[11]]) as usize;
        assert_eq!(total, buf.len());
        assert_eq!(total % 4, 0);
        let jl = u32::from_le_bytes([buf[12], buf[13], buf[14], buf[15]]) as usize;
        assert_eq!(&buf[16..20], b"JSON");
        let v: serde_json::Value = serde_json::from_slice(&buf[20..20 + jl]).expect("json");
        assert_eq!(v["accessors"][2]["count"], 36);
        assert_eq!(&buf[20 + jl + 4..20 + jl + 8], b"BIN\0");
    }
}
