//! The part of astropy's ECSV text format that the archive's files use: notes and units in `#` lines, then a table
//! with spaces between the columns.

use anyhow::{Context, Result, ensure};

pub struct Ecsv<'a> {
    head: Vec<&'a str>,
    pub names: Vec<&'a str>,
    rows: Vec<Vec<&'a str>>,
}

/// The value of a line like `# - {Exposure Start: 56181.0189443}`.
pub fn note<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    text.lines().take_while(|l| l.starts_with('#')).find_map(|l| {
        let v = l.strip_prefix("# - {")?.strip_prefix(key)?.strip_prefix(':')?.trim();
        Some(v.strip_suffix('}')?.trim_matches('\''))
    })
}

impl<'a> Ecsv<'a> {
    pub fn parse(text: &'a str) -> Result<Ecsv<'a>> {
        ensure!(text.starts_with("# %ECSV"), "not an ECSV file");
        let mut lines = text.lines();
        let head: Vec<&str> = lines.by_ref().take_while(|l| l.starts_with('#')).collect();
        // The names follow the last `#` line, and `take_while` has consumed them.
        let names: Vec<&str> = text.lines().nth(head.len()).context("no column names")?.split(' ').collect();
        let rows: Vec<Vec<&str>> = lines.filter(|l| !l.is_empty()).map(|l| l.split(' ').collect()).collect();
        ensure!(rows.iter().all(|r| r.len() == names.len()), "a row has the wrong number of columns");
        Ok(Ecsv { head, names, rows })
    }
    pub fn len(&self) -> usize {
        self.rows.len()
    }
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }
    /// Numbers of a column, NaN where missing.
    pub fn numbers(&self, name: &str) -> Result<Vec<f64>> {
        let c = self.names.iter().position(|n| *n == name).with_context(|| format!("no column {name}"))?;
        Ok(self.rows.iter().map(|r| r[c].parse().unwrap_or(f64::NAN)).collect())
    }
    pub fn unit(&self, name: &str) -> Option<&'a str> {
        let start = format!("# - {{name: {name}, unit: ");
        self.head.iter().find_map(|l| l.strip_prefix(&start)?.split([',', '}']).next())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_notes_units_and_rows() {
        let t = "# %ECSV 1.0\n# ---\n# - {name: t, datatype: float64}\n# - {name: f, unit: Jy, datatype: float64}\n# - {target_name: 'A B'}\nt f\n1 2.5\n2 \"\"\n3 nan\n";
        let e = Ecsv::parse(t).unwrap();
        assert_eq!((e.len(), e.unit("f"), e.unit("t")), (3, Some("Jy"), None));
        assert_eq!(e.numbers("t").unwrap(), [1.0, 2.0, 3.0]);
        let f = e.numbers("f").unwrap();
        assert!(f[0] == 2.5 && f[1].is_nan() && f[2].is_nan());
        assert_eq!(note(t, "target_name"), Some("A B"));
        assert!(e.numbers("g").is_err() && Ecsv::parse("t f\n1 2\n").is_err());
    }
}
