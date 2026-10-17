//! ISO 10303-21 exchange structure ("part 21" clear-text encoding): lexer, parser with
//! lazy instance decoding, validation and writer.
//!
//! Conception (français) : la lecture se fait en deux temps. Un premier passage lexical
//! découpe la section DATA en enregistrements `#id = … ;` (en respectant chaînes et
//! commentaires) et n'en retient que la plage d'octets ; chaque instance n'est décodée
//! qu'au premier accès (`StepFile::get`), puis mise en cache. Les références `#n` restent
//! des identifiants : elles sont résolues à la demande, ce qui autorise les références en
//! avant et évite de construire un graphe complet pour un fichier dont on ne lit qu'une
//! partie. Toutes les erreurs sont typées (jamais de panique) et des limites bornent la
//! taille du fichier, le nombre d'instances, la profondeur d'imbrication et la longueur
//! des chaînes.

use crate::error::{StepError, StepResult};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::OnceLock;

/// A parameter value of an entity instance.
#[derive(Debug, Clone, PartialEq)]
pub enum Param {
    /// `$`: unset optional attribute.
    Unset,
    /// `*`: attribute derived in a subtype (redeclared).
    Derived,
    /// Integer literal.
    Integer(i64),
    /// Real literal.
    Real(f64),
    /// String literal, escapes decoded.
    String(String),
    /// Enumeration literal (`.NAME.`), without the dots; booleans are `T` / `F`.
    Enum(String),
    /// Binary literal (hexadecimal digits, first digit = unused bits).
    Binary(String),
    /// Reference to an entity instance (`#n`).
    Ref(u64),
    /// Aggregate `( … )`.
    List(Vec<Param>),
    /// Typed parameter, e.g. `LENGTH_MEASURE(2.5)`.
    Typed(String, Box<Param>),
}

impl Param {
    /// Numeric value (reals, integers and typed numeric parameters).
    pub fn as_real(&self) -> Option<f64> {
        match self {
            Param::Real(r) => Some(*r),
            Param::Integer(i) => Some(*i as f64),
            Param::Typed(_, p) => p.as_real(),
            _ => None,
        }
    }

    /// Integer value (integers, and reals with no fractional part).
    pub fn as_int(&self) -> Option<i64> {
        match self {
            Param::Integer(i) => Some(*i),
            Param::Real(r) if r.fract() == 0.0 && r.abs() < 9.0e15 => Some(*r as i64),
            Param::Typed(_, p) => p.as_int(),
            _ => None,
        }
    }

    /// String value.
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Param::String(s) => Some(s),
            Param::Typed(_, p) => p.as_str(),
            _ => None,
        }
    }

    /// Enumeration literal.
    pub fn as_enum(&self) -> Option<&str> {
        match self {
            Param::Enum(s) => Some(s),
            Param::Typed(_, p) => p.as_enum(),
            _ => None,
        }
    }

    /// Boolean (`.T.` / `.F.`); `None` for `.U.` and anything else.
    pub fn as_bool(&self) -> Option<bool> {
        match self.as_enum()? {
            "T" | "TRUE" => Some(true),
            "F" | "FALSE" => Some(false),
            _ => None,
        }
    }

    /// Referenced instance id.
    pub fn as_ref_id(&self) -> Option<u64> {
        match self {
            Param::Ref(r) => Some(*r),
            Param::Typed(_, p) => p.as_ref_id(),
            _ => None,
        }
    }

    /// Aggregate items.
    pub fn as_list(&self) -> Option<&[Param]> {
        match self {
            Param::List(l) => Some(l),
            Param::Typed(_, p) => p.as_list(),
            _ => None,
        }
    }

    /// `true` for `$`.
    pub fn is_unset(&self) -> bool {
        matches!(self, Param::Unset)
    }

    fn collect_refs(&self, out: &mut Vec<u64>) {
        match self {
            Param::Ref(r) => out.push(*r),
            Param::List(l) => l.iter().for_each(|p| p.collect_refs(out)),
            Param::Typed(_, p) => p.collect_refs(out),
            _ => {}
        }
    }
}

/// One entity record: `NAME(params)`.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    /// Entity name (upper case).
    pub name: String,
    /// Parameters.
    pub params: Vec<Param>,
}

impl Record {
    /// Creates a record.
    pub fn new(name: impl Into<String>, params: Vec<Param>) -> Self {
        Self {
            name: name.into(),
            params,
        }
    }
}

/// An entity instance: a simple record, or a complex instance (several partial entity
/// records, `( A(..) B(..) )`).
#[derive(Debug, Clone, PartialEq)]
pub enum Instance {
    /// `#n = NAME(…);`
    Simple(Record),
    /// `#n = ( A(…) B(…) … );`
    Complex(Vec<Record>),
}

impl Instance {
    /// All records (one for a simple instance).
    pub fn records(&self) -> &[Record] {
        match self {
            Instance::Simple(r) => std::slice::from_ref(r),
            Instance::Complex(v) => v,
        }
    }

    /// Entity name of a simple instance; `None` for complex instances.
    pub fn simple_name(&self) -> Option<&str> {
        match self {
            Instance::Simple(r) => Some(&r.name),
            Instance::Complex(_) => None,
        }
    }

    /// Display name: the entity name, or the partial names joined by `+`.
    pub fn type_label(&self) -> String {
        match self {
            Instance::Simple(r) => r.name.clone(),
            Instance::Complex(v) => v
                .iter()
                .map(|r| r.name.as_str())
                .collect::<Vec<_>>()
                .join("+"),
        }
    }

    /// `true` if the instance is (or, for complex instances, contains) entity `name`.
    pub fn is(&self, name: &str) -> bool {
        self.records().iter().any(|r| r.name == name)
    }

    /// The record of entity `name`.
    pub fn record(&self, name: &str) -> Option<&Record> {
        self.records().iter().find(|r| r.name == name)
    }

    /// Parameters of a simple instance (empty for a complex instance).
    pub fn params(&self) -> &[Param] {
        match self {
            Instance::Simple(r) => &r.params,
            Instance::Complex(_) => &[],
        }
    }

    /// Attributes in the order of a simple instance of the leaf entity: a simple
    /// instance returns its parameters; a complex one concatenates the parameters of its
    /// partial records listed in `supertype_order` (from the root supertype down).
    pub fn flattened<'a>(&'a self, supertype_order: &[&str]) -> Vec<&'a Param> {
        match self {
            Instance::Simple(r) => r.params.iter().collect(),
            Instance::Complex(v) => supertype_order
                .iter()
                .filter_map(|n| v.iter().find(|r| r.name == *n))
                .flat_map(|r| r.params.iter())
                .collect(),
        }
    }

    /// Every instance id referenced by the parameters.
    pub fn references(&self) -> Vec<u64> {
        let mut out = Vec::new();
        for r in self.records() {
            for p in &r.params {
                p.collect_refs(&mut out);
            }
        }
        out
    }
}

/// Resource limits of the reader.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Maximum input size in bytes.
    pub max_bytes: usize,
    /// Maximum number of entity instances.
    pub max_instances: usize,
    /// Maximum nesting depth of aggregates.
    pub max_depth: usize,
    /// Maximum length of a single string literal (bytes).
    pub max_string: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            max_bytes: 512 << 20,
            max_instances: 20_000_000,
            max_depth: 32,
            max_string: 1 << 20,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TokKind {
    Keyword,
    UserKeyword,
    Integer,
    Real,
    Str,
    Enum,
    Binary,
    Ref,
    LParen,
    RParen,
    Comma,
    Semi,
    Eq,
    Dollar,
    Star,
}

#[derive(Debug, Clone, Copy)]
struct Tok {
    kind: TokKind,
    /// Content span (without delimiters for strings, enums, binaries and references).
    start: usize,
    end: usize,
    line: u32,
}

struct Lexer<'a> {
    src: &'a [u8],
    pos: usize,
    end: usize,
    line: u32,
    max_string: usize,
}

impl<'a> Lexer<'a> {
    fn new(src: &'a [u8], start: usize, end: usize, line: u32, max_string: usize) -> Self {
        Self {
            src,
            pos: start,
            end: end.min(src.len()),
            line,
            max_string,
        }
    }

    fn peek_byte(&self, off: usize) -> Option<u8> {
        let i = self.pos + off;
        if i < self.end {
            Some(self.src[i])
        } else {
            None
        }
    }

    fn err(&self, msg: impl Into<String>) -> StepError {
        StepError::syntax(self.line, msg)
    }

    fn skip_trivia(&mut self) -> StepResult<()> {
        loop {
            match self.peek_byte(0) {
                Some(b'\n') => {
                    self.line += 1;
                    self.pos += 1;
                }
                Some(b' ' | b'\t' | b'\r' | 0x0c | 0x0b) => self.pos += 1,
                Some(b'/') if self.peek_byte(1) == Some(b'*') => {
                    let start_line = self.line;
                    self.pos += 2;
                    loop {
                        match self.peek_byte(0) {
                            None => {
                                return Err(StepError::syntax(start_line, "unterminated comment"));
                            }
                            Some(b'*') if self.peek_byte(1) == Some(b'/') => {
                                self.pos += 2;
                                break;
                            }
                            Some(b'\n') => {
                                self.line += 1;
                                self.pos += 1;
                            }
                            Some(_) => self.pos += 1,
                        }
                    }
                }
                _ => return Ok(()),
            }
        }
    }

    fn tok(&self, kind: TokKind, start: usize, end: usize, line: u32) -> Tok {
        Tok {
            kind,
            start,
            end,
            line,
        }
    }

    fn next_tok(&mut self) -> StepResult<Option<Tok>> {
        self.skip_trivia()?;
        let Some(c) = self.peek_byte(0) else {
            return Ok(None);
        };
        let line = self.line;
        let start = self.pos;
        let single = |kind| Some((kind, 1usize));
        let simple = match c {
            b'(' => single(TokKind::LParen),
            b')' => single(TokKind::RParen),
            b',' => single(TokKind::Comma),
            b';' => single(TokKind::Semi),
            b'=' => single(TokKind::Eq),
            b'$' => single(TokKind::Dollar),
            b'*' => single(TokKind::Star),
            _ => None,
        };
        if let Some((kind, n)) = simple {
            self.pos += n;
            return Ok(Some(self.tok(kind, start, self.pos, line)));
        }
        match c {
            b'\'' => {
                self.pos += 1;
                let content = self.pos;
                loop {
                    match self.peek_byte(0) {
                        None => return Err(StepError::syntax(line, "unterminated string")),
                        Some(b'\'') => {
                            if self.peek_byte(1) == Some(b'\'') {
                                self.pos += 2;
                            } else {
                                let end = self.pos;
                                self.pos += 1;
                                if end - content > self.max_string {
                                    return Err(StepError::Limit(format!(
                                        "string of {} bytes at line {line}",
                                        end - content
                                    )));
                                }
                                return Ok(Some(self.tok(TokKind::Str, content, end, line)));
                            }
                        }
                        Some(b'\n') => {
                            self.line += 1;
                            self.pos += 1;
                        }
                        Some(_) => self.pos += 1,
                    }
                }
            }
            b'"' => {
                self.pos += 1;
                let content = self.pos;
                loop {
                    match self.peek_byte(0) {
                        None => return Err(StepError::syntax(line, "unterminated binary")),
                        Some(b'"') => {
                            let end = self.pos;
                            self.pos += 1;
                            return Ok(Some(self.tok(TokKind::Binary, content, end, line)));
                        }
                        Some(b) if b.is_ascii_hexdigit() => self.pos += 1,
                        Some(_) => {
                            return Err(StepError::syntax(line, "invalid digit in binary"));
                        }
                    }
                }
            }
            b'#' => {
                self.pos += 1;
                let content = self.pos;
                while self.peek_byte(0).is_some_and(|b| b.is_ascii_digit()) {
                    self.pos += 1;
                }
                if self.pos == content {
                    return Err(self.err(
                        "`#` must be followed by an instance number (named constants are \
                         not supported)",
                    ));
                }
                Ok(Some(self.tok(TokKind::Ref, content, self.pos, line)))
            }
            b'.' => {
                self.pos += 1;
                let content = self.pos;
                while self
                    .peek_byte(0)
                    .is_some_and(|b| b.is_ascii_alphanumeric() || b == b'_')
                {
                    self.pos += 1;
                }
                if self.pos == content || self.peek_byte(0) != Some(b'.') {
                    return Err(self.err("malformed enumeration literal"));
                }
                let end = self.pos;
                self.pos += 1;
                Ok(Some(self.tok(TokKind::Enum, content, end, line)))
            }
            b'0'..=b'9' | b'+' | b'-' => {
                if matches!(c, b'+' | b'-') {
                    self.pos += 1;
                }
                let digits = self.pos;
                while self.peek_byte(0).is_some_and(|b| b.is_ascii_digit()) {
                    self.pos += 1;
                }
                if self.pos == digits {
                    return Err(self.err("sign not followed by a digit"));
                }
                let mut real = false;
                if self.peek_byte(0) == Some(b'.') {
                    real = true;
                    self.pos += 1;
                    while self.peek_byte(0).is_some_and(|b| b.is_ascii_digit()) {
                        self.pos += 1;
                    }
                }
                if matches!(self.peek_byte(0), Some(b'E' | b'e' | b'D' | b'd')) {
                    let save = self.pos;
                    self.pos += 1;
                    if matches!(self.peek_byte(0), Some(b'+' | b'-')) {
                        self.pos += 1;
                    }
                    let ed = self.pos;
                    while self.peek_byte(0).is_some_and(|b| b.is_ascii_digit()) {
                        self.pos += 1;
                    }
                    if self.pos == ed {
                        self.pos = save;
                    } else {
                        real = true;
                    }
                }
                let kind = if real {
                    TokKind::Real
                } else {
                    TokKind::Integer
                };
                Ok(Some(self.tok(kind, start, self.pos, line)))
            }
            b'!' | b'A'..=b'Z' | b'a'..=b'z' | b'_' => {
                if c == b'!' {
                    self.pos += 1;
                }
                let content = self.pos;
                while self
                    .peek_byte(0)
                    .is_some_and(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
                {
                    self.pos += 1;
                }
                if self.pos == content {
                    return Err(self.err("`!` must be followed by a keyword"));
                }
                let kind = if c == b'!' {
                    TokKind::UserKeyword
                } else {
                    TokKind::Keyword
                };
                Ok(Some(self.tok(kind, content, self.pos, line)))
            }
            other => Err(self.err(format!(
                "unexpected character {}",
                if other.is_ascii_graphic() {
                    format!("`{}`", other as char)
                } else {
                    format!("0x{other:02X}")
                }
            ))),
        }
    }
}

/// Decodes the content of a string literal (between the quotes): doubled quotes,
/// `\\`, `\S\`, `\P?\`, `\X\hh`, `\X2\…\X0\`, `\X4\…\X0\`. Line breaks inside the
/// literal are not significant and are dropped. Unknown escapes are kept literally.
pub fn decode_string(raw: &[u8]) -> String {
    let mut out = String::with_capacity(raw.len());
    let hex = |b: &[u8]| -> Option<u32> {
        let s = std::str::from_utf8(b).ok()?;
        u32::from_str_radix(s, 16).ok()
    };
    let mut i = 0;
    while i < raw.len() {
        let c = raw[i];
        match c {
            b'\'' if raw.get(i + 1) == Some(&b'\'') => {
                out.push('\'');
                i += 2;
            }
            b'\n' | b'\r' => i += 1,
            b'\\' => {
                let rest = &raw[i..];
                if rest.starts_with(b"\\\\") {
                    out.push('\\');
                    i += 2;
                } else if rest.starts_with(b"\\S\\") && rest.len() >= 4 {
                    out.push(char::from(rest[3].wrapping_add(128)));
                    i += 4;
                } else if rest.len() >= 4
                    && rest[1] == b'P'
                    && rest[3] == b'\\'
                    && rest[2].is_ascii_uppercase()
                {
                    // Code page selection: only ISO 8859-1 (page A) is mapped exactly;
                    // `\S\` characters of other pages are decoded as Latin-1.
                    i += 4;
                } else if rest.starts_with(b"\\X\\") && rest.len() >= 5 {
                    match hex(&rest[3..5]).and_then(char::from_u32) {
                        Some(ch) => {
                            out.push(ch);
                            i += 5;
                        }
                        None => {
                            out.push('\\');
                            i += 1;
                        }
                    }
                } else if rest.starts_with(b"\\X2\\") || rest.starts_with(b"\\X4\\") {
                    let width = if rest[2] == b'2' { 4 } else { 8 };
                    let mut j = 4;
                    let mut units: Vec<u32> = Vec::new();
                    let mut ok = false;
                    while j + width <= rest.len() {
                        if rest[j..].starts_with(b"\\X0\\") {
                            ok = true;
                            break;
                        }
                        match hex(&rest[j..j + width]) {
                            Some(u) => units.push(u),
                            None => break,
                        }
                        j += width;
                    }
                    if !ok && rest[j..].starts_with(b"\\X0\\") {
                        ok = true;
                    }
                    if ok {
                        if width == 4 {
                            let u16s: Vec<u16> = units.iter().map(|&u| u as u16).collect();
                            out.extend(
                                char::decode_utf16(u16s)
                                    .map(|r| r.unwrap_or(char::REPLACEMENT_CHARACTER)),
                            );
                        } else {
                            out.extend(
                                units
                                    .iter()
                                    .map(|&u| char::from_u32(u).unwrap_or('\u{FFFD}')),
                            );
                        }
                        i += j + 4;
                    } else {
                        out.push('\\');
                        i += 1;
                    }
                } else if rest.starts_with(b"\\N\\") {
                    i += 3;
                } else {
                    out.push('\\');
                    i += 1;
                }
            }
            _ if c < 0x80 => {
                out.push(c as char);
                i += 1;
            }
            _ => {
                // Non-ASCII bytes are not allowed by the standard; accept UTF-8 (common
                // in practice) and fall back to Latin-1.
                let len = match c {
                    0xC0..=0xDF => 2,
                    0xE0..=0xEF => 3,
                    0xF0..=0xF7 => 4,
                    _ => 1,
                };
                match raw
                    .get(i..i + len)
                    .and_then(|s| std::str::from_utf8(s).ok())
                {
                    Some(s) if len > 1 => {
                        out.push_str(s);
                        i += len;
                    }
                    _ => {
                        out.push(char::from(c));
                        i += 1;
                    }
                }
            }
        }
    }
    out
}

/// Encodes a string as the content of a part 21 string literal (without the quotes):
/// printable ASCII is kept (quote and backslash doubled), other characters use the
/// `\X\`, `\X2\` and `\X4\` escapes.
pub fn encode_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    let mut wide: Vec<char> = Vec::new();
    let flush = |wide: &mut Vec<char>, out: &mut String| {
        if wide.is_empty() {
            return;
        }
        let bmp = wide.iter().all(|c| (*c as u32) <= 0xFFFF);
        if bmp {
            out.push_str("\\X2\\");
            for c in wide.iter() {
                let _ = write!(out, "{:04X}", *c as u32);
            }
        } else {
            out.push_str("\\X4\\");
            for c in wide.iter() {
                let _ = write!(out, "{:08X}", *c as u32);
            }
        }
        out.push_str("\\X0\\");
        wide.clear();
    };
    for c in s.chars() {
        let u = c as u32;
        if (0x20..0x7F).contains(&u) {
            flush(&mut wide, &mut out);
            match c {
                '\'' => out.push_str("''"),
                '\\' => out.push_str("\\\\"),
                _ => out.push(c),
            }
        } else if u < 0x20 || u == 0x7F {
            flush(&mut wide, &mut out);
            let _ = write!(out, "\\X\\{u:02X}");
        } else {
            wide.push(c);
        }
    }
    flush(&mut wide, &mut out);
    out
}

/// Formats a real so that it is a valid part 21 real literal (always a decimal point,
/// upper-case exponent) and reads back to the same `f64`.
pub fn format_real(x: f64) -> String {
    if !x.is_finite() {
        return "0.".into();
    }
    let s = format!("{x:?}");
    match s.split_once('e') {
        Some((m, e)) => {
            let m = if m.contains('.') {
                m.to_string()
            } else {
                format!("{m}.")
            };
            format!("{m}E{e}")
        }
        None if s.contains('.') => s,
        None => format!("{s}."),
    }
}

fn write_param(out: &mut String, p: &Param) {
    match p {
        Param::Unset => out.push('$'),
        Param::Derived => out.push('*'),
        Param::Integer(i) => {
            let _ = write!(out, "{i}");
        }
        Param::Real(r) => out.push_str(&format_real(*r)),
        Param::String(s) => {
            out.push('\'');
            out.push_str(&encode_string(s));
            out.push('\'');
        }
        Param::Enum(e) => {
            let _ = write!(out, ".{e}.");
        }
        Param::Binary(b) => {
            let _ = write!(out, "\"{b}\"");
        }
        Param::Ref(r) => {
            let _ = write!(out, "#{r}");
        }
        Param::List(l) => {
            out.push('(');
            for (i, q) in l.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                write_param(out, q);
            }
            out.push(')');
        }
        Param::Typed(n, q) => {
            out.push_str(n);
            out.push('(');
            write_param(out, q);
            out.push(')');
        }
    }
}

fn write_record(out: &mut String, r: &Record) {
    out.push_str(&r.name);
    out.push('(');
    for (i, p) in r.params.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        write_param(out, p);
    }
    out.push(')');
}

/// Writes one instance in part 21 syntax (without the `#n=` prefix and `;`).
pub fn format_instance(inst: &Instance) -> String {
    let mut s = String::new();
    match inst {
        Instance::Simple(r) => write_record(&mut s, r),
        Instance::Complex(v) => {
            s.push('(');
            for (i, r) in v.iter().enumerate() {
                if i > 0 {
                    s.push(' ');
                }
                write_record(&mut s, r);
            }
            s.push(')');
        }
    }
    s
}

/// Header section content (FILE_DESCRIPTION, FILE_NAME, FILE_SCHEMA).
#[derive(Debug, Clone, PartialEq)]
pub struct Header {
    /// FILE_DESCRIPTION.description.
    pub description: Vec<String>,
    /// FILE_DESCRIPTION.implementation_level (`2;1` for edition 2 conformance class 1).
    pub implementation_level: String,
    /// FILE_NAME.name.
    pub name: String,
    /// FILE_NAME.time_stamp (ISO 8601).
    pub time_stamp: String,
    /// FILE_NAME.author.
    pub author: Vec<String>,
    /// FILE_NAME.organization.
    pub organization: Vec<String>,
    /// FILE_NAME.preprocessor_version.
    pub preprocessor_version: String,
    /// FILE_NAME.originating_system.
    pub originating_system: String,
    /// FILE_NAME.authorization.
    pub authorization: String,
    /// FILE_SCHEMA.schema_identifiers.
    pub schemas: Vec<String>,
}

impl Header {
    fn strings(v: &[String]) -> Param {
        Param::List(v.iter().map(|s| Param::String(s.clone())).collect())
    }

    /// The three header records.
    pub fn records(&self) -> Vec<Record> {
        vec![
            Record::new(
                "FILE_DESCRIPTION",
                vec![
                    Self::strings(&self.description),
                    Param::String(self.implementation_level.clone()),
                ],
            ),
            Record::new(
                "FILE_NAME",
                vec![
                    Param::String(self.name.clone()),
                    Param::String(self.time_stamp.clone()),
                    Self::strings(&self.author),
                    Self::strings(&self.organization),
                    Param::String(self.preprocessor_version.clone()),
                    Param::String(self.originating_system.clone()),
                    Param::String(self.authorization.clone()),
                ],
            ),
            Record::new("FILE_SCHEMA", vec![Self::strings(&self.schemas)]),
        ]
    }
}

/// Incremental writer of an exchange structure: instances get consecutive ids.
#[derive(Debug, Clone)]
pub struct Part21Writer {
    header: Vec<Record>,
    body: String,
    next: u64,
}

impl Part21Writer {
    /// Starts a file with the given header.
    pub fn new(header: &Header) -> Self {
        Self {
            header: header.records(),
            body: String::new(),
            next: 1,
        }
    }

    /// Adds a simple instance and returns its id.
    pub fn add(&mut self, name: &str, params: Vec<Param>) -> u64 {
        self.add_instance(&Instance::Simple(Record::new(name, params)))
    }

    /// Adds a complex instance (partial records must be given in alphabetical order, as
    /// the standard requires).
    pub fn add_complex(&mut self, records: Vec<Record>) -> u64 {
        self.add_instance(&Instance::Complex(records))
    }

    /// Adds any instance.
    pub fn add_instance(&mut self, inst: &Instance) -> u64 {
        let id = self.next;
        self.next += 1;
        let _ = writeln!(self.body, "#{id}={};", format_instance(inst));
        id
    }

    /// Number of instances written so far.
    pub fn count(&self) -> u64 {
        self.next - 1
    }

    /// Final text.
    pub fn finish(self) -> String {
        let mut out = String::with_capacity(self.body.len() + 512);
        out.push_str("ISO-10303-21;\nHEADER;\n");
        for r in &self.header {
            write_record(&mut out, r);
            out.push_str(";\n");
        }
        out.push_str("ENDSEC;\nDATA;\n");
        out.push_str(&self.body);
        out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        out
    }
}

/// Shortcut constructors for writer parameters.
pub mod p {
    use super::Param;

    /// String parameter.
    pub fn s(v: &str) -> Param {
        Param::String(v.to_string())
    }
    /// Real parameter.
    pub fn r(v: f64) -> Param {
        Param::Real(v)
    }
    /// Integer parameter.
    pub fn i(v: i64) -> Param {
        Param::Integer(v)
    }
    /// Reference parameter.
    pub fn id(v: u64) -> Param {
        Param::Ref(v)
    }
    /// Enumeration parameter.
    pub fn e(v: &str) -> Param {
        Param::Enum(v.to_string())
    }
    /// Boolean parameter.
    pub fn b(v: bool) -> Param {
        Param::Enum(if v { "T" } else { "F" }.into())
    }
    /// List of references.
    pub fn ids(v: &[u64]) -> Param {
        Param::List(v.iter().map(|&x| Param::Ref(x)).collect())
    }
    /// List of reals.
    pub fn reals(v: &[f64]) -> Param {
        Param::List(v.iter().map(|&x| Param::Real(x)).collect())
    }
    /// List of parameters.
    pub fn list(v: Vec<Param>) -> Param {
        Param::List(v)
    }
    /// Typed parameter.
    pub fn typed(name: &str, v: Param) -> Param {
        Param::Typed(name.to_string(), Box::new(v))
    }
}

struct Slot {
    start: usize,
    end: usize,
    line: u32,
    cell: OnceLock<Result<Instance, StepError>>,
}

/// A parsed exchange structure. Instances are decoded lazily on first access.
pub struct StepFile {
    src: Vec<u8>,
    header: Vec<Record>,
    slots: HashMap<u64, Slot>,
    order: Vec<u64>,
    limits: Limits,
}

impl std::fmt::Debug for StepFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("StepFile")
            .field("bytes", &self.src.len())
            .field("instances", &self.order.len())
            .field("schemas", &self.schemas())
            .finish()
    }
}

/// Result of [`StepFile::validate`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ValidationReport {
    /// Number of instances.
    pub instances: usize,
    /// Instances that failed to decode, with the error.
    pub malformed: Vec<(u64, String)>,
    /// References to undefined instances: (referencing instance, missing id).
    pub dangling: Vec<(u64, u64)>,
    /// Instance count per entity type (complex instances as `A+B+…`).
    pub types: std::collections::BTreeMap<String, usize>,
}

impl ValidationReport {
    /// `true` when every instance decodes and every reference resolves.
    pub fn is_ok(&self) -> bool {
        self.malformed.is_empty() && self.dangling.is_empty()
    }
}

struct Parser<'a> {
    lex: Lexer<'a>,
    peeked: Option<Tok>,
    max_depth: usize,
}

impl<'a> Parser<'a> {
    fn new(lex: Lexer<'a>, max_depth: usize) -> Self {
        Self {
            lex,
            peeked: None,
            max_depth,
        }
    }

    fn src(&self) -> &'a [u8] {
        self.lex.src
    }

    fn text(&self, t: &Tok) -> &'a str {
        std::str::from_utf8(&self.src()[t.start..t.end]).unwrap_or("")
    }

    fn next(&mut self) -> StepResult<Option<Tok>> {
        if let Some(t) = self.peeked.take() {
            return Ok(Some(t));
        }
        self.lex.next_tok()
    }

    fn peek(&mut self) -> StepResult<Option<Tok>> {
        if self.peeked.is_none() {
            self.peeked = self.lex.next_tok()?;
        }
        Ok(self.peeked)
    }

    fn line(&self) -> u32 {
        self.peeked.map_or(self.lex.line, |t| t.line)
    }

    fn need(&mut self, what: &str) -> StepResult<Tok> {
        let line = self.line();
        self.next()?.ok_or_else(|| {
            StepError::syntax(line, format!("unexpected end of file, expected {what}"))
        })
    }

    fn expect(&mut self, kind: TokKind, what: &str) -> StepResult<Tok> {
        let t = self.need(what)?;
        if t.kind != kind {
            return Err(StepError::syntax(
                t.line,
                format!("expected {what}, found `{}`", self.describe(&t)),
            ));
        }
        Ok(t)
    }

    fn describe(&self, t: &Tok) -> String {
        let s = String::from_utf8_lossy(&self.src()[t.start..t.end]);
        let s: String = s.chars().take(40).collect();
        match t.kind {
            TokKind::Str => format!("'{s}'"),
            TokKind::Ref => format!("#{s}"),
            TokKind::Enum => format!(".{s}."),
            _ => s,
        }
    }

    fn keyword(&mut self) -> StepResult<(String, u32)> {
        let t = self.need("an entity name")?;
        match t.kind {
            TokKind::Keyword => Ok((self.text(&t).to_ascii_uppercase(), t.line)),
            TokKind::UserKeyword => {
                Ok((format!("!{}", self.text(&t).to_ascii_uppercase()), t.line))
            }
            _ => Err(StepError::syntax(
                t.line,
                format!("expected an entity name, found `{}`", self.describe(&t)),
            )),
        }
    }

    /// Parses `( params )` after the opening parenthesis has been consumed.
    fn params_after_open(&mut self, depth: usize) -> StepResult<Vec<Param>> {
        if depth > self.max_depth {
            return Err(StepError::Limit(format!(
                "aggregates nested deeper than {} levels (line {})",
                self.max_depth,
                self.line()
            )));
        }
        let mut out = Vec::new();
        if let Some(t) = self.peek()? {
            if t.kind == TokKind::RParen {
                self.next()?;
                return Ok(out);
            }
        }
        loop {
            out.push(self.param(depth)?);
            let t = self.need("`,` or `)`")?;
            match t.kind {
                TokKind::Comma => {}
                TokKind::RParen => return Ok(out),
                _ => {
                    return Err(StepError::syntax(
                        t.line,
                        format!("expected `,` or `)`, found `{}`", self.describe(&t)),
                    ));
                }
            }
        }
    }

    fn param(&mut self, depth: usize) -> StepResult<Param> {
        let t = self.need("a parameter")?;
        let text = self.text(&t);
        Ok(match t.kind {
            TokKind::Dollar => Param::Unset,
            TokKind::Star => Param::Derived,
            TokKind::Integer => match text.parse::<i64>() {
                Ok(i) => Param::Integer(i),
                Err(_) => Param::Real(
                    text.parse::<f64>()
                        .map_err(|_| StepError::syntax(t.line, format!("bad integer `{text}`")))?,
                ),
            },
            TokKind::Real => {
                let norm = text.replace(['D', 'd'], "E");
                let v = norm
                    .parse::<f64>()
                    .map_err(|_| StepError::syntax(t.line, format!("bad real `{text}`")))?;
                Param::Real(v)
            }
            TokKind::Str => Param::String(decode_string(&self.src()[t.start..t.end])),
            TokKind::Enum => Param::Enum(text.to_ascii_uppercase()),
            TokKind::Binary => Param::Binary(text.to_string()),
            TokKind::Ref => Param::Ref(
                text.parse::<u64>()
                    .map_err(|_| StepError::syntax(t.line, format!("bad instance id #{text}")))?,
            ),
            TokKind::LParen => Param::List(self.params_after_open(depth + 1)?),
            TokKind::Keyword | TokKind::UserKeyword => {
                let name = text.to_ascii_uppercase();
                self.expect(TokKind::LParen, "`(` after a type name")?;
                let mut inner = self.params_after_open(depth + 1)?;
                let v = if inner.len() == 1 {
                    inner.pop().unwrap_or(Param::Unset)
                } else {
                    Param::List(inner)
                };
                Param::Typed(name, Box::new(v))
            }
            _ => {
                return Err(StepError::syntax(
                    t.line,
                    format!("expected a parameter, found `{}`", self.describe(&t)),
                ));
            }
        })
    }

    fn record(&mut self) -> StepResult<Record> {
        let (name, _) = self.keyword()?;
        self.expect(TokKind::LParen, "`(`")?;
        let params = self.params_after_open(0)?;
        Ok(Record { name, params })
    }

    /// Instance body after `#n =`, including the final `;`.
    fn instance(&mut self) -> StepResult<Instance> {
        let inst = match self.peek()? {
            Some(t) if t.kind == TokKind::LParen => {
                self.next()?;
                let mut recs = Vec::new();
                loop {
                    match self.peek()? {
                        Some(t) if t.kind == TokKind::RParen => {
                            self.next()?;
                            break;
                        }
                        _ => recs.push(self.record()?),
                    }
                }
                if recs.is_empty() {
                    return Err(StepError::syntax(self.line(), "empty complex instance"));
                }
                Instance::Complex(recs)
            }
            _ => Instance::Simple(self.record()?),
        };
        self.expect(TokKind::Semi, "`;` after an instance")?;
        if let Some(t) = self.next()? {
            return Err(StepError::syntax(
                t.line,
                format!("unexpected `{}` after an instance", self.describe(&t)),
            ));
        }
        Ok(inst)
    }
}

impl StepFile {
    /// Parses an exchange structure with the default [`Limits`].
    pub fn parse(bytes: &[u8]) -> StepResult<Self> {
        Self::parse_with_limits(bytes, Limits::default())
    }

    /// Parses an exchange structure (header eagerly, data instances lazily).
    pub fn parse_with_limits(bytes: &[u8], limits: Limits) -> StepResult<Self> {
        if bytes.len() > limits.max_bytes {
            return Err(StepError::Limit(format!(
                "file of {} bytes exceeds the limit of {} bytes",
                bytes.len(),
                limits.max_bytes
            )));
        }
        let src = bytes.to_vec();
        let mut header = Vec::new();
        let mut slots: HashMap<u64, Slot> = HashMap::new();
        let mut order = Vec::new();
        {
            let lex = Lexer::new(&src, 0, src.len(), 1, limits.max_string);
            let mut p = Parser::new(lex, limits.max_depth);
            let (magic, line) = p
                .keyword()
                .map_err(|_| StepError::syntax(1, "not a STEP file: `ISO-10303-21;` expected"))?;
            if magic != "ISO-10303-21" {
                return Err(StepError::syntax(
                    line,
                    format!("not a STEP file: `ISO-10303-21;` expected, found `{magic}`"),
                ));
            }
            p.expect(TokKind::Semi, "`;`")?;
            let mut seen_end = false;
            let mut seen_header = false;
            while let Some(t) = p.next()? {
                if t.kind != TokKind::Keyword {
                    return Err(StepError::syntax(
                        t.line,
                        format!("expected a section keyword, found `{}`", p.describe(&t)),
                    ));
                }
                let kw = p.text(&t).to_ascii_uppercase();
                match kw.as_str() {
                    "HEADER" => {
                        p.expect(TokKind::Semi, "`;` after HEADER")?;
                        loop {
                            match p.peek()? {
                                Some(t)
                                    if t.kind == TokKind::Keyword
                                        && p.text(&t).eq_ignore_ascii_case("ENDSEC") =>
                                {
                                    p.next()?;
                                    p.expect(TokKind::Semi, "`;` after ENDSEC")?;
                                    break;
                                }
                                _ => {
                                    header.push(p.record()?);
                                    p.expect(TokKind::Semi, "`;` after a header entity")?;
                                }
                            }
                        }
                        seen_header = true;
                    }
                    "DATA" => {
                        if let Some(t) = p.peek()? {
                            if t.kind == TokKind::LParen {
                                p.next()?;
                                let _ = p.params_after_open(0)?;
                            }
                        }
                        p.expect(TokKind::Semi, "`;` after DATA")?;
                        loop {
                            let t = p.need("an instance or ENDSEC")?;
                            match t.kind {
                                TokKind::Keyword if p.text(&t).eq_ignore_ascii_case("ENDSEC") => {
                                    p.expect(TokKind::Semi, "`;` after ENDSEC")?;
                                    break;
                                }
                                TokKind::Ref => {
                                    let id = p.text(&t).parse::<u64>().map_err(|_| {
                                        StepError::syntax(t.line, "bad instance id")
                                    })?;
                                    p.expect(TokKind::Eq, "`=` after an instance id")?;
                                    let start = p.lex.pos;
                                    let line = p.lex.line;
                                    let mut depth = 0usize;
                                    let end = loop {
                                        let t = p.need("`;` ending the instance")?;
                                        match t.kind {
                                            TokKind::LParen => depth += 1,
                                            TokKind::RParen => {
                                                depth = depth.checked_sub(1).ok_or_else(|| {
                                                    StepError::syntax(t.line, "unbalanced `)`")
                                                })?;
                                            }
                                            TokKind::Semi if depth == 0 => break t.end,
                                            TokKind::Semi => {
                                                return Err(StepError::syntax(
                                                    t.line,
                                                    format!("`;` inside instance #{id}"),
                                                ));
                                            }
                                            _ => {}
                                        }
                                    };
                                    if slots.len() >= limits.max_instances {
                                        return Err(StepError::Limit(format!(
                                            "more than {} instances",
                                            limits.max_instances
                                        )));
                                    }
                                    let slot = Slot {
                                        start,
                                        end,
                                        line,
                                        cell: OnceLock::new(),
                                    };
                                    if slots.insert(id, slot).is_some() {
                                        return Err(StepError::syntax(
                                            t.line,
                                            format!("instance #{id} is defined twice"),
                                        ));
                                    }
                                    order.push(id);
                                }
                                _ => {
                                    return Err(StepError::syntax(
                                        t.line,
                                        format!(
                                            "expected an instance `#n=…;` or ENDSEC, found `{}`",
                                            p.describe(&t)
                                        ),
                                    ));
                                }
                            }
                        }
                    }
                    "ANCHOR" | "REFERENCE" | "SIGNATURE" => {
                        // Edition 3 sections: not used here; skip their content.
                        loop {
                            let t = p.need("ENDSEC")?;
                            if t.kind == TokKind::Keyword
                                && p.text(&t).eq_ignore_ascii_case("ENDSEC")
                            {
                                p.expect(TokKind::Semi, "`;` after ENDSEC")?;
                                break;
                            }
                        }
                    }
                    "END-ISO-10303-21" => {
                        if let Some(t) = p.peek()? {
                            if t.kind == TokKind::Semi {
                                p.next()?;
                            }
                        }
                        seen_end = true;
                        break;
                    }
                    other => {
                        return Err(StepError::syntax(
                            t.line,
                            format!("unknown section `{other}`"),
                        ));
                    }
                }
            }
            if !seen_header {
                return Err(StepError::syntax(p.line(), "missing HEADER section"));
            }
            if !seen_end {
                return Err(StepError::syntax(
                    p.line(),
                    "missing `END-ISO-10303-21;` (truncated file?)",
                ));
            }
        }
        Ok(Self {
            src,
            header,
            slots,
            order,
            limits,
        })
    }

    /// Header records (FILE_DESCRIPTION, FILE_NAME, FILE_SCHEMA…).
    pub fn header(&self) -> &[Record] {
        &self.header
    }

    /// The header record named `name`.
    pub fn header_record(&self, name: &str) -> Option<&Record> {
        self.header.iter().find(|r| r.name == name)
    }

    /// Schema identifiers of FILE_SCHEMA.
    pub fn schemas(&self) -> Vec<String> {
        self.header_record("FILE_SCHEMA")
            .and_then(|r| r.params.first())
            .and_then(Param::as_list)
            .map(|l| {
                l.iter()
                    .filter_map(|p| p.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default()
    }

    /// Number of data instances.
    pub fn len(&self) -> usize {
        self.order.len()
    }

    /// `true` if the data section is empty.
    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// Instance ids in file order.
    pub fn ids(&self) -> &[u64] {
        &self.order
    }

    /// `true` if instance `id` is defined.
    pub fn contains(&self, id: u64) -> bool {
        self.slots.contains_key(&id)
    }

    /// Line on which instance `id` starts.
    pub fn line_of(&self, id: u64) -> Option<u32> {
        self.slots.get(&id).map(|s| s.line)
    }

    /// Decodes (once) and returns instance `id`.
    pub fn get(&self, id: u64) -> StepResult<&Instance> {
        let slot = self.slots.get(&id).ok_or(StepError::Dangling(id))?;
        let r = slot.cell.get_or_init(|| {
            let lex = Lexer::new(
                &self.src,
                slot.start,
                slot.end,
                slot.line,
                self.limits.max_string,
            );
            Parser::new(lex, self.limits.max_depth)
                .instance()
                .map_err(|e| match e {
                    StepError::Syntax { line, message } => StepError::Syntax {
                        line,
                        message: format!("instance #{id}: {message}"),
                    },
                    other => other,
                })
        });
        r.as_ref().map_err(Clone::clone)
    }

    /// Decodes every instance and checks that all references resolve.
    pub fn validate(&self) -> ValidationReport {
        let mut rep = ValidationReport {
            instances: self.order.len(),
            ..ValidationReport::default()
        };
        for &id in &self.order {
            match self.get(id) {
                Ok(inst) => {
                    *rep.types.entry(inst.type_label()).or_insert(0) += 1;
                    for r in inst.references() {
                        if !self.contains(r) {
                            rep.dangling.push((id, r));
                        }
                    }
                }
                Err(e) => rep.malformed.push((id, e.to_string())),
            }
        }
        rep
    }

    /// Ids of the instances that are (or contain) entity `name`, in file order. Decodes
    /// every instance on first call.
    pub fn instances_of(&self, name: &str) -> Vec<u64> {
        self.order
            .iter()
            .copied()
            .filter(|&id| self.get(id).is_ok_and(|i| i.is(name)))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SMALL: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('a test'),'2;1');\n\
        FILE_NAME('x.stp','2026-01-01T00:00:00',('me'),(''),'','','');\n\
        FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n\
        /* a comment ; with ( */\n#1=CARTESIAN_POINT('it''s',(0.,1.5E+01,-2));\n\
        #2=DIRECTION('',(0.,0.,1.));\n#3=AXIS2_PLACEMENT_3D('',#1,#2,$);\n\
        #4=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
        #5=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.5),#4);\n\
        #6=PRODUCT('p','\\X2\\00E9\\X0\\t\\S\\i','',(#99));\nENDSEC;\nEND-ISO-10303-21;\n";

    #[test]
    fn parses_header_and_lazy_instances() {
        let f = StepFile::parse(SMALL.as_bytes()).expect("parse");
        assert_eq!(f.len(), 6);
        assert_eq!(
            f.schemas(),
            vec!["AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }"]
        );
        let p = f.get(1).expect("#1");
        assert_eq!(p.simple_name(), Some("CARTESIAN_POINT"));
        assert_eq!(p.params()[0].as_str(), Some("it's"));
        let c: Vec<f64> = p.params()[1]
            .as_list()
            .expect("list")
            .iter()
            .filter_map(Param::as_real)
            .collect();
        assert_eq!(c, vec![0.0, 15.0, -2.0]);
        let u = f.get(4).expect("#4");
        assert!(u.is("SI_UNIT") && u.is("LENGTH_UNIT"));
        assert_eq!(
            u.record("SI_UNIT").expect("si").params[0].as_enum(),
            Some("MILLI")
        );
        let m = f.get(5).expect("#5");
        assert_eq!(m.params()[1].as_real(), Some(2.5));
        assert_eq!(f.get(6).expect("#6").params()[1].as_str(), Some("été"));
        assert!(matches!(f.get(7), Err(StepError::Dangling(7))));
        let v = f.validate();
        assert_eq!(v.dangling, vec![(6, 99)]);
        assert!(v.malformed.is_empty());
    }

    #[test]
    fn strings_roundtrip_through_escapes() {
        for s in [
            "plain",
            "it's \\ back",
            "été — 日本",
            "emoji 🙂 x",
            "tab\tnew\nline",
        ] {
            let enc = encode_string(s);
            assert!(enc.bytes().all(|b| (0x20..0x7F).contains(&b)), "{enc}");
            assert_eq!(decode_string(enc.as_bytes()), s);
        }
        assert_eq!(decode_string(b"\\X\\E9t\\X\\E9"), "été");
        assert_eq!(decode_string(b"a\\PA\\\\S\\i"), "a\u{e9}");
    }

    #[test]
    fn reals_are_valid_literals_and_roundtrip() {
        for x in [0.0, 1.0, -2.5, 1e-7, 1.5e20, 123456789.0, 0.1, -3.0e-300] {
            let s = format_real(x);
            assert!(s.contains('.'), "{s}");
            assert_eq!(s.parse::<f64>().expect("parse"), x, "{s}");
        }
        assert_eq!(format_real(1e-7), "1.E-7");
    }

    #[test]
    fn writer_output_reparses() {
        let h = Header {
            description: vec!["d".into()],
            implementation_level: "2;1".into(),
            name: "n".into(),
            time_stamp: "t".into(),
            author: vec!["a".into()],
            organization: vec!["o".into()],
            preprocessor_version: "p".into(),
            originating_system: "s".into(),
            authorization: String::new(),
            schemas: vec!["AUTOMOTIVE_DESIGN".into()],
        };
        let mut w = Part21Writer::new(&h);
        let a = w.add(
            "CARTESIAN_POINT",
            vec![p::s("o'k"), p::reals(&[0.0, 1e-9, 2.0])],
        );
        let b = w.add_complex(vec![
            Record::new("LENGTH_UNIT", vec![]),
            Record::new("NAMED_UNIT", vec![Param::Derived]),
            Record::new("SI_UNIT", vec![p::e("MILLI"), p::e("METRE")]),
        ]);
        w.add(
            "X",
            vec![
                p::ids(&[a, b]),
                p::typed("LENGTH_MEASURE", p::r(1.0)),
                Param::Unset,
            ],
        );
        let text = w.finish();
        let f = StepFile::parse(text.as_bytes()).expect("reparse");
        assert!(f.validate().is_ok());
        assert_eq!(f.get(a).expect("a").params()[0].as_str(), Some("o'k"));
        assert!(f.get(b).expect("b").is("SI_UNIT"));
    }

    #[test]
    fn errors_are_reported_with_lines() {
        let bad = SMALL.replace(
            "#2=DIRECTION('',(0.,0.,1.));",
            "#2=DIRECTION('',(0.,0.,1.);",
        );
        let f = StepFile::parse(bad.as_bytes());
        assert!(f.is_err() || f.as_ref().is_ok_and(|f| f.get(2).is_err()));
        let trunc = &SMALL[..SMALL.len() / 2];
        assert!(StepFile::parse(trunc.as_bytes()).is_err());
        let dup = SMALL.replace("#2=", "#1=");
        assert!(matches!(
            StepFile::parse(dup.as_bytes()),
            Err(StepError::Syntax { .. })
        ));
        let deep = format!(
            "ISO-10303-21;HEADER;ENDSEC;DATA;#1=A({}{});ENDSEC;END-ISO-10303-21;",
            "(".repeat(100),
            ")".repeat(100)
        );
        let f = StepFile::parse(deep.as_bytes()).expect("index pass");
        assert!(matches!(f.get(1), Err(StepError::Limit(_))));
        let limits = Limits {
            max_bytes: 10,
            ..Limits::default()
        };
        assert!(matches!(
            StepFile::parse_with_limits(SMALL.as_bytes(), limits),
            Err(StepError::Limit(_))
        ));
    }
}
