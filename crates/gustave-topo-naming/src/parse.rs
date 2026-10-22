//! Text forms of the identifiers: `FromStr` for [`TopoId`], [`EdgeId`] and [`VertexId`].
//!
//! Grammar (whitespace allowed around `&` and `#`):
//!
//! ```text
//! face   := feature "/" role
//! role   := "start" | "end" | "side[" n ":" n "]" | "rev[" n ":" n "]"
//!         | "imported[" n "]" | "in" n "(" face ")"
//!         | "fillet[" edge "]" | "chamfer[" edge "]" | "corner[" vertex "]"
//!         | "i" n "(" face ")" | "offset(" face ")"
//!         | "flank[+]" | "flank[-]" | "crest" | "root" | "runout"
//! edge   := face "&" face [ "#" n ]
//! vertex := face ("&" face)+ [ "#" n ]
//! ```
//!
//! A feature name is any non-empty text without `/`, `&`, `#`, brackets or parentheses.

use crate::id::{EdgeId, FaceRole, ThreadPart, TopoId, VertexId};
use std::str::FromStr;
use thiserror::Error;

/// A malformed identifier.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("`{text}` is not a valid {what} name ({hint})")]
pub struct ParseIdError {
    /// The text that was parsed.
    pub text: String,
    /// `face`, `edge` or `vertex`.
    pub what: &'static str,
    /// What was expected, with an example.
    pub hint: String,
}

/// Maximum nesting depth accepted by the parser (bounded recursion on user input).
const MAX_DEPTH: usize = 64;

struct Parser<'a> {
    s: &'a str,
    pos: usize,
    depth: usize,
}

type PResult<T> = Result<T, String>;

impl<'a> Parser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            s,
            pos: 0,
            depth: 0,
        }
    }

    fn rest(&self) -> &'a str {
        &self.s[self.pos..]
    }

    fn ws(&mut self) {
        let r = self.rest();
        self.pos += r.len() - r.trim_start().len();
    }

    fn eat(&mut self, tok: &str) -> bool {
        if self.rest().starts_with(tok) {
            self.pos += tok.len();
            true
        } else {
            false
        }
    }

    fn expect(&mut self, tok: &str) -> PResult<()> {
        if self.eat(tok) {
            Ok(())
        } else {
            Err(format!("expected `{tok}` at position {}", self.pos))
        }
    }

    fn number(&mut self) -> PResult<u32> {
        let r = self.rest();
        let len = r.bytes().take_while(u8::is_ascii_digit).count();
        if len == 0 {
            return Err(format!("expected a number at position {}", self.pos));
        }
        let n = r[..len]
            .parse()
            .map_err(|_| format!("number too large at position {}", self.pos))?;
        self.pos += len;
        Ok(n)
    }

    fn face(&mut self) -> PResult<TopoId> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("name nested too deeply".into());
        }
        self.ws();
        let r = self.rest();
        let len = r
            .find(['/', '&', '#', '[', ']', '(', ')'])
            .unwrap_or(r.len());
        let feature = r[..len].trim();
        if feature.is_empty() {
            return Err(format!("missing feature name at position {}", self.pos));
        }
        let feature = feature.to_string();
        self.pos += len;
        self.expect("/")?;
        let role = if self.eat("start") {
            FaceRole::StartCap
        } else if self.eat("end") {
            FaceRole::EndCap
        } else if self.eat("side[") {
            let (l, s) = self.pair()?;
            FaceRole::Side {
                loop_index: l,
                segment_index: s,
            }
        } else if self.eat("rev[") {
            let (l, s) = self.pair()?;
            FaceRole::Revolved {
                loop_index: l,
                segment_index: s,
            }
        } else if self.eat("imported[") {
            let index = self.number()?;
            self.expect("]")?;
            FaceRole::Imported { index }
        } else if self.eat("fillet[") {
            let edge = self.edge()?;
            self.ws();
            self.expect("]")?;
            FaceRole::Fillet {
                edge: Box::new(edge),
            }
        } else if self.eat("chamfer[") {
            let edge = self.edge()?;
            self.ws();
            self.expect("]")?;
            FaceRole::Chamfer {
                edge: Box::new(edge),
            }
        } else if self.eat("corner[") {
            let vertex = self.vertex()?;
            self.ws();
            self.expect("]")?;
            FaceRole::Corner {
                vertex: Box::new(vertex),
            }
        } else if self.eat("offset(") {
            let original = self.face()?;
            self.ws();
            self.expect(")")?;
            FaceRole::Offset {
                original: Box::new(original),
            }
        } else if let Some(part) = [
            ThreadPart::FlankPlus,
            ThreadPart::FlankMinus,
            ThreadPart::Crest,
            ThreadPart::Root,
            ThreadPart::Runout,
        ]
        .into_iter()
        .find(|p| self.rest().starts_with(p.as_str()))
        {
            self.pos += part.as_str().len();
            FaceRole::Thread { part }
        } else if self.rest().starts_with("in") {
            self.pos += 2;
            let input = self.number()?;
            self.expect("(")?;
            let original = self.face()?;
            self.ws();
            self.expect(")")?;
            FaceRole::FromInput {
                input,
                original: Box::new(original),
            }
        } else if self.eat("i") {
            let index = self.number()?;
            self.expect("(")?;
            let original = self.face()?;
            self.ws();
            self.expect(")")?;
            FaceRole::Instance {
                index,
                original: Box::new(original),
            }
        } else {
            return Err(format!("unknown face role at position {}", self.pos));
        };
        self.depth -= 1;
        Ok(TopoId::new(feature, role))
    }

    fn pair(&mut self) -> PResult<(u32, u32)> {
        self.ws();
        let a = self.number()?;
        self.ws();
        self.expect(":")?;
        self.ws();
        let b = self.number()?;
        self.ws();
        self.expect("]")?;
        Ok((a, b))
    }

    fn faces_and_index(&mut self) -> PResult<(Vec<TopoId>, Option<u32>)> {
        let mut faces = vec![self.face()?];
        loop {
            self.ws();
            if !self.eat("&") {
                break;
            }
            faces.push(self.face()?);
        }
        self.ws();
        let index = if self.eat("#") {
            self.ws();
            Some(self.number()?)
        } else {
            None
        };
        Ok((faces, index))
    }

    fn edge(&mut self) -> PResult<EdgeId> {
        let (faces, index) = self.faces_and_index()?;
        let [a, b]: [TopoId; 2] = faces
            .try_into()
            .map_err(|_| "an edge is named by exactly two faces joined by `&`".to_string())?;
        Ok(EdgeId::new(a, b).with_index(index))
    }

    fn vertex(&mut self) -> PResult<VertexId> {
        let (faces, index) = self.faces_and_index()?;
        if faces.len() < 2 {
            return Err("a vertex is named by at least two faces joined by `&`".into());
        }
        Ok(VertexId::new(faces).with_index(index))
    }

    fn finish<T>(mut self, v: T) -> PResult<T> {
        self.ws();
        if self.pos == self.s.len() {
            Ok(v)
        } else {
            Err(format!("unexpected text at position {}", self.pos))
        }
    }
}

impl FromStr for TopoId {
    type Err = ParseIdError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut p = Parser::new(s);
        p.face()
            .and_then(|v| p.finish(v))
            .map_err(|hint| ParseIdError {
                text: s.to_string(),
                what: "face",
                hint: format!("{hint}; e.g. `Extrude1/side[2:5]`"),
            })
    }
}

impl FromStr for EdgeId {
    type Err = ParseIdError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut p = Parser::new(s);
        p.edge()
            .and_then(|v| p.finish(v))
            .map_err(|hint| ParseIdError {
                text: s.to_string(),
                what: "edge",
                hint: format!("{hint}; e.g. `Extrude1/end & Extrude1/side[0:1]`"),
            })
    }
}

impl FromStr for VertexId {
    type Err = ParseIdError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut p = Parser::new(s);
        p.vertex()
            .and_then(|v| p.finish(v))
            .map_err(|hint| ParseIdError {
                text: s.to_string(),
                what: "vertex",
                hint: format!(
                    "{hint}; e.g. `Extrude1/end & Extrude1/side[0:0] & Extrude1/side[0:1]`"
                ),
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn side(f: &str, l: u32, s: u32) -> TopoId {
        TopoId::new(
            f,
            FaceRole::Side {
                loop_index: l,
                segment_index: s,
            },
        )
    }

    #[test]
    fn faces_edges_vertices_roundtrip() {
        let e = EdgeId::new(TopoId::new("E1", FaceRole::EndCap), side("E1", 2, 5));
        let v = VertexId::new(vec![
            TopoId::new("E1", FaceRole::EndCap),
            side("E1", 2, 5),
            side("E1", 2, 6),
        ]);
        let faces = [
            side("Extrude1", 2, 5),
            TopoId::new("E", FaceRole::StartCap),
            TopoId::new(
                "R",
                FaceRole::Revolved {
                    loop_index: 0,
                    segment_index: 1,
                },
            ),
            TopoId::new("I", FaceRole::Imported { index: 3 }),
            TopoId::from_input("Cut2", 0, TopoId::from_input("Cut1", 1, side("E", 0, 1))),
            TopoId::new(
                "F1",
                FaceRole::Fillet {
                    edge: Box::new(e.clone()),
                },
            ),
            TopoId::new(
                "C1",
                FaceRole::Chamfer {
                    edge: Box::new(e.clone().with_index(Some(2))),
                },
            ),
            TopoId::new(
                "F2",
                FaceRole::Corner {
                    vertex: Box::new(v.clone()),
                },
            ),
            TopoId::from_input(
                "Cut3",
                1,
                TopoId::new(
                    "F1",
                    FaceRole::Fillet {
                        edge: Box::new(e.clone()),
                    },
                ),
            ),
            TopoId::new(
                "Pattern1",
                FaceRole::Instance {
                    index: 3,
                    original: Box::new(side("Extrude1", 2, 5)),
                },
            ),
            TopoId::new(
                "Thread1",
                FaceRole::Thread {
                    part: ThreadPart::FlankPlus,
                },
            ),
            TopoId::new(
                "Thread1",
                FaceRole::Thread {
                    part: ThreadPart::FlankMinus,
                },
            ),
            TopoId::from_input(
                "Cut5",
                1,
                TopoId::new(
                    "Thread1",
                    FaceRole::Thread {
                        part: ThreadPart::Runout,
                    },
                ),
            ),
            TopoId::from_input(
                "Cut4",
                0,
                TopoId::new(
                    "Shell1",
                    FaceRole::Offset {
                        original: Box::new(TopoId::new("E", FaceRole::EndCap)),
                    },
                ),
            ),
        ];
        for f in faces {
            let text = f.to_string();
            assert_eq!(text.parse::<TopoId>(), Ok(f.clone()), "{text}");
        }
        assert_eq!(e.to_string().parse::<EdgeId>(), Ok(e.clone()));
        let e2 = e.clone().with_index(Some(1));
        assert_eq!(e2.to_string(), format!("{e} #1"));
        assert_eq!(e2.to_string().parse::<EdgeId>(), Ok(e2));
        assert_eq!(v.to_string().parse::<VertexId>(), Ok(v.clone()));
        // Order of the faces does not matter.
        let swapped = format!("{} & {}", e.faces[1], e.faces[0]);
        assert_eq!(swapped.parse::<EdgeId>(), Ok(e));
    }

    #[test]
    fn rejects_malformed_names() {
        for bad in [
            "",
            "x",
            "/start",
            "E/side[1]",
            "E/in0(E/start",
            "E/what",
            "E/start junk",
            "E/fillet[E/start]",
            "E/side[1:99999999999]",
            "E/i(E/start)",
            "E/i2E/start",
            "E/offset(E/start",
        ] {
            assert!(bad.parse::<TopoId>().is_err(), "{bad}");
        }
        for bad in [
            "E/start",
            "E/start & ",
            "E/start & E/end & E/side[0:0]",
            "E/a & E/b",
        ] {
            assert!(bad.parse::<EdgeId>().is_err(), "{bad}");
        }
        assert!("E/start".parse::<VertexId>().is_err());
        let deep = "F/in0(".repeat(200) + "E/start" + &")".repeat(200);
        assert!(deep.parse::<TopoId>().is_err());
    }

    proptest! {
        #[test]
        fn parser_never_panics(s in "\\PC{0,64}") {
            let _ = s.parse::<TopoId>();
            let _ = s.parse::<EdgeId>();
            let _ = s.parse::<VertexId>();
        }
    }
}
