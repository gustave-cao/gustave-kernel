//! 3MF writer (3D Manufacturing Format, core specification).
//!
//! The package is a ZIP archive with `[Content_Types].xml`, `_rels/.rels` and the model
//! part `3D/3dmodel.model` holding one mesh object in millimetres.

use crate::error::{KResult, KernelError};
use crate::mesh::Mesh;
use std::fmt::Write as _;
use std::io::{Seek, Write};
use zip::write::SimpleFileOptions;

const CONTENT_TYPES: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>
</Types>
"#;

const RELS: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>
"#;

fn xml_escape(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            '\'' => o.push_str("&apos;"),
            c if (c as u32) < 0x20 && c != '\t' && c != '\n' && c != '\r' => o.push(' '),
            c => o.push(c),
        }
    }
    o
}

/// Builds the XML of the model part.
pub(crate) fn model_xml(mesh: &Mesh, name: &str) -> String {
    let mut s = String::with_capacity(64 + mesh.vertex_count() * 48 + mesh.triangle_count() * 40);
    s.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    s.push_str(
        "<model unit=\"millimeter\" xml:lang=\"en-US\" \
         xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">\n",
    );
    s.push_str(" <metadata name=\"Application\">Gustave</metadata>\n");
    s.push_str(" <resources>\n");
    let _ = writeln!(
        s,
        "  <object id=\"1\" type=\"model\" name=\"{}\">",
        xml_escape(name)
    );
    s.push_str("   <mesh>\n    <vertices>\n");
    for p in &mesh.positions {
        let _ = writeln!(
            s,
            "     <vertex x=\"{}\" y=\"{}\" z=\"{}\"/>",
            p.x, p.y, p.z
        );
    }
    s.push_str("    </vertices>\n    <triangles>\n");
    for t in &mesh.triangles {
        let _ = writeln!(
            s,
            "     <triangle v1=\"{}\" v2=\"{}\" v3=\"{}\"/>",
            t[0], t[1], t[2]
        );
    }
    s.push_str("    </triangles>\n   </mesh>\n  </object>\n </resources>\n");
    s.push_str(" <build>\n  <item objectid=\"1\"/>\n </build>\n</model>\n");
    s
}

/// Writes the mesh as a 3MF package.
pub fn write_3mf<W: Write + Seek>(mesh: &Mesh, name: &str, w: W) -> KResult<()> {
    let zerr = |e: zip::result::ZipError| KernelError::Format(format!("zip: {e}"));
    let mut z = zip::ZipWriter::new(w);
    let opts = SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);
    z.start_file("[Content_Types].xml", opts).map_err(zerr)?;
    z.write_all(CONTENT_TYPES.as_bytes())?;
    z.start_file("_rels/.rels", opts).map_err(zerr)?;
    z.write_all(RELS.as_bytes())?;
    z.start_file("3D/3dmodel.model", opts).map_err(zerr)?;
    z.write_all(model_xml(mesh, name).as_bytes())?;
    z.finish().map_err(zerr)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::tests::box_mesh;
    use std::io::{Cursor, Read};

    #[test]
    fn package_contains_model() {
        let m = box_mesh(1.0, 1.0, 1.0);
        let mut cur = Cursor::new(Vec::new());
        write_3mf(&m, "a <box>", &mut cur).expect("write");
        let mut zip = zip::ZipArchive::new(Cursor::new(cur.into_inner())).expect("zip");
        let mut xml = String::new();
        zip.by_name("3D/3dmodel.model")
            .expect("model")
            .read_to_string(&mut xml)
            .expect("read");
        assert_eq!(xml.matches("<vertex ").count(), 8);
        assert_eq!(xml.matches("<triangle ").count(), 12);
        assert!(xml.contains("a &lt;box&gt;"));
        assert!(zip.by_name("[Content_Types].xml").is_ok());
        assert!(zip.by_name("_rels/.rels").is_ok());
    }
}
