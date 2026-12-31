//! GATK `GATKReport` v1.1 tables as `BaseRecalibrator` writes them (`GATKReportTable.write`,
//! `SORT_BY_COLUMN`), and the reader `ApplyBQSR` needs.

use crate::java_number_format::java_fixed;
use std::cmp::Ordering;

/// One cell. The variant decides both formatting and sort order, as the Java object type does.
#[derive(Debug, Clone, PartialEq)]
pub enum Cell {
    Str(String),
    Long(i64),
    /// A double and the decimals of its column format (`%.Nf`).
    Double(f64, usize),
}

impl Cell {
    fn formatted(&self) -> String {
        match self {
            Cell::Str(s) => s.clone(),
            Cell::Long(v) => v.to_string(),
            Cell::Double(v, d) => {
                if v.is_finite() {
                    java_fixed(*v, *d)
                } else {
                    java_double_to_string(*v)
                }
            }
        }
    }
}

fn java_double_to_string(v: f64) -> String {
    if v.is_nan() {
        "NaN".into()
    } else if v > 0.0 {
        "Infinity".into()
    } else {
        "-Infinity".into()
    }
}

/// `GATKReportTable.ROW_COMPARATOR`: per column, same types compare by value, mixed types by
/// `toString`.
fn cmp_cell(a: &Cell, b: &Cell) -> Ordering {
    match (a, b) {
        (Cell::Str(x), Cell::Str(y)) => x.as_bytes().cmp(y.as_bytes()),
        (Cell::Long(x), Cell::Long(y)) => x.cmp(y),
        // `Double.compareTo`.
        (Cell::Double(x, _), Cell::Double(y, _)) => java_double_compare(*x, *y),
        _ => a.formatted().as_bytes().cmp(b.formatted().as_bytes()),
    }
}

fn java_double_compare(x: f64, y: f64) -> Ordering {
    let key = |v: f64| -> i64 {
        let bits = if v.is_nan() {
            0x7ff8_0000_0000_0000u64
        } else {
            v.to_bits()
        };
        let b = bits as i64;
        if b < 0 {
            b ^ i64::MAX
        } else {
            b
        }
    };
    key(x).cmp(&key(y))
}

/// commons-lang3 `NumberUtils.isCreatable`, for the forms these tables can contain.
fn is_creatable(s: &str) -> bool {
    let t = s.strip_prefix(['+', '-']).unwrap_or(s);
    if t.is_empty() {
        return false;
    }
    if let Some(hex) = t.strip_prefix("0x").or_else(|| t.strip_prefix("0X")) {
        return !hex.is_empty() && hex.bytes().all(|c| c.is_ascii_hexdigit());
    }
    let body = t.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(t);
    if let Some(int) = t.strip_suffix(['l', 'L']) {
        return !int.is_empty() && int.bytes().all(|c| c.is_ascii_digit());
    }
    let (mant, exp) = match body.find(['e', 'E']) {
        Some(i) => (&body[..i], Some(&body[i + 1..])),
        None => (body, None),
    };
    if let Some(e) = exp {
        let e = e.strip_prefix(['+', '-']).unwrap_or(e);
        if e.is_empty() || !e.bytes().all(|c| c.is_ascii_digit()) {
            return false;
        }
    }
    let mut digits = 0;
    let mut dots = 0;
    for c in mant.bytes() {
        match c {
            b'0'..=b'9' => digits += 1,
            b'.' => dots += 1,
            _ => return false,
        }
    }
    digits > 0 && dots <= 1
}

/// `GATKReportColumn.isRightAlign`.
fn is_right_align(v: &str) -> bool {
    matches!(v, "null" | "NA" | "Infinity" | "-Infinity" | "NaN") || is_creatable(v.trim())
}

pub struct Column {
    pub name: String,
    /// The format string written in the table header (`%s`, `%d`, `%.4f`, ...).
    pub format: String,
}

pub struct Table {
    pub name: String,
    pub description: String,
    pub columns: Vec<Column>,
    pub rows: Vec<Vec<Cell>>,
}

impl Table {
    pub fn new(name: &str, description: &str, columns: &[(&str, &str)]) -> Self {
        Self {
            name: name.to_string(),
            description: description.to_string(),
            columns: columns
                .iter()
                .map(|(n, f)| Column {
                    name: (*n).to_string(),
                    format: if f.is_empty() {
                        "%s".to_string()
                    } else {
                        (*f).to_string()
                    },
                })
                .collect(),
            rows: Vec::new(),
        }
    }

    /// `write(out, SORT_BY_COLUMN)`.
    pub fn write(&self, out: &mut String) {
        let mut rows: Vec<&Vec<Cell>> = self.rows.iter().collect();
        rows.sort_by(|a, b| {
            for (x, y) in a.iter().zip(b.iter()) {
                let o = cmp_cell(x, y);
                if o != Ordering::Equal {
                    return o;
                }
            }
            Ordering::Equal
        });
        let formatted: Vec<Vec<String>> = rows
            .iter()
            .map(|r| r.iter().map(Cell::formatted).collect())
            .collect();
        // Widths and alignment come from every value ever set (row order does not matter).
        let ncol = self.columns.len();
        let mut width: Vec<usize> = self.columns.iter().map(|c| c.name.len()).collect();
        let mut right = vec![true; ncol];
        for r in &formatted {
            for (i, v) in r.iter().enumerate() {
                if !v.is_empty() {
                    width[i] = width[i].max(v.len());
                    if right[i] && !is_right_align(v) {
                        right[i] = false;
                    }
                }
            }
        }
        out.push_str(&format!("#:GATKTable:{}:{}", ncol, rows.len()));
        for c in &self.columns {
            out.push(':');
            out.push_str(&c.format);
        }
        out.push_str(":;\n");
        out.push_str(&format!("#:GATKTable:{}:{}\n", self.name, self.description));
        let mut line = String::new();
        for (i, c) in self.columns.iter().enumerate() {
            if i > 0 {
                line.push_str("  ");
            }
            line.push_str(&format!("{:<w$}", c.name, w = width[i]));
        }
        out.push_str(&line);
        out.push('\n');
        for r in &formatted {
            let mut line = String::new();
            for (i, v) in r.iter().enumerate() {
                if i > 0 {
                    line.push_str("  ");
                }
                if right[i] {
                    line.push_str(&format!("{:>w$}", v, w = width[i]));
                } else {
                    line.push_str(&format!("{:<w$}", v, w = width[i]));
                }
            }
            out.push_str(&line);
            out.push('\n');
        }
        out.push('\n');
    }
}

/// `GATKReport.print`.
pub fn write_report(tables: &[Table]) -> String {
    let mut out = format!("#:GATKReport.v1.1:{}\n", tables.len());
    for t in tables {
        t.write(&mut out);
    }
    out
}

/// A parsed table: column names and the rows as text.
pub struct ParsedTable {
    pub name: String,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

/// Reads the tables of a GATKReport v1.1 file. Values are whitespace-separated (no BQSR value
/// contains whitespace).
pub fn parse_report(text: &str) -> Result<Vec<ParsedTable>, String> {
    let mut lines = text.lines().peekable();
    let first = lines.next().ok_or("empty report")?;
    if !first.starts_with("#:GATKReport.v1.") {
        return Err(format!("not a GATKReport v1.x: {first}"));
    }
    let mut tables = Vec::new();
    while let Some(line) = lines.next() {
        if !line.starts_with("#:GATKTable:") {
            continue;
        }
        let parts: Vec<&str> = line.split(':').collect();
        let nrows: usize = parts
            .get(3)
            .and_then(|v| v.parse().ok())
            .ok_or("bad table header")?;
        let name_line = lines.next().ok_or("missing table name line")?;
        let name = name_line
            .strip_prefix("#:GATKTable:")
            .and_then(|r| r.split(':').next())
            .ok_or("bad table name line")?
            .to_string();
        let header = lines.next().ok_or("missing column header")?;
        let columns: Vec<String> = header.split_whitespace().map(str::to_string).collect();
        let mut rows = Vec::with_capacity(nrows);
        for _ in 0..nrows {
            let row = lines.next().ok_or("table ended early")?;
            rows.push(row.split_whitespace().map(str::to_string).collect());
        }
        tables.push(ParsedTable {
            name,
            columns,
            rows,
        });
    }
    Ok(tables)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_layout_matches_gatk() {
        let mut t = Table::new(
            "RecalTable1",
            "",
            &[
                ("ReadGroup", "%s"),
                ("QualityScore", "%d"),
                ("EventType", "%s"),
                ("EmpiricalQuality", "%.4f"),
                ("Observations", "%d"),
                ("Errors", "%.2f"),
            ],
        );
        t.rows.push(vec![
            Cell::Str("rg1".into()),
            Cell::Long(30),
            Cell::Str("M".into()),
            Cell::Double(29.0, 4),
            Cell::Long(1000),
            Cell::Double(1.0, 2),
        ]);
        t.rows.push(vec![
            Cell::Str("rg1".into()),
            Cell::Long(6),
            Cell::Str("M".into()),
            Cell::Double(6.0, 4),
            Cell::Long(10),
            Cell::Double(2.0, 2),
        ]);
        let mut out = String::new();
        t.write(&mut out);
        let expected = "#:GATKTable:6:2:%s:%d:%s:%.4f:%d:%.2f:;\n#:GATKTable:RecalTable1:\nReadGroup  QualityScore  EventType  EmpiricalQuality  Observations  Errors\nrg1                   6  M                    6.0000            10    2.00\nrg1                  30  M                   29.0000          1000    1.00\n\n";
        assert_eq!(out, expected);
        let parsed = parse_report(&format!("#:GATKReport.v1.1:1\n{out}")).unwrap();
        assert_eq!(parsed[0].rows[1][1], "30");
    }

    #[test]
    fn creatable_numbers() {
        assert!(is_creatable("6"));
        assert!(is_creatable("-12"));
        assert!(is_creatable("45.0000"));
        assert!(!is_creatable("AC"));
        assert!(!is_creatable("H0164.2"));
    }
}
