//! The tables and their columns. `docs/photometry-format.md` says what each column means.

use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, RecordBatch, new_null_array};
use arrow::compute::{SortColumn, lexsort_to_indices, take};
use arrow::datatypes::{DataType, Field, Float64Type, Schema};
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Table {
    Bands,
    Exposures,
    Sources,
    Measurements,
    Detections,
    Events,
    Objects,
    Links,
    LinkMembers,
}

#[derive(Clone, Copy)]
enum Kind {
    Text,
    Float,
    Int,
    Short,
    Bool,
    Floats,
    Ints,
}
use Kind::*;

/// Names separated by spaces, their type, and whether they may be null.
type Columns = &'static [(&'static str, Kind, bool)];

impl Table {
    pub const ALL: [Table; 9] = [
        Table::Bands, Table::Exposures, Table::Sources, Table::Measurements, Table::Detections, Table::Events, Table::Objects,
        Table::Links, Table::LinkMembers,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Table::Bands => "bands",
            Table::Exposures => "exposures",
            Table::Sources => "sources",
            Table::Measurements => "measurements",
            Table::Detections => "detections",
            Table::Events => "events",
            Table::Objects => "objects",
            Table::Links => "links",
            Table::LinkMembers => "link_members",
        }
    }

    pub fn sort_key(self) -> &'static [&'static str] {
        match self {
            Table::Bands => &["band"],
            Table::Exposures => &["healpix29", "time", "exposure_id"],
            Table::Sources => &["healpix29", "source_id", "band"],
            Table::Measurements => &["source_id", "band", "time"],
            Table::Detections => &["healpix29", "time", "exposure_id"],
            Table::Events => &["healpix29", "time_peak", "event_id"],
            Table::Objects => &["object_id", "dataset", "source_id"],
            Table::Links => &["link_id"],
            Table::LinkMembers => &["link_id", "time"],
        }
    }

    fn columns(self) -> Columns {
        match self {
            Table::Bands => &[
                ("dataset band native_unit", Text, false),
                ("wavelength_nm ujy_per_native scale_error", Float, true),
            ],
            Table::Exposures => &[
                ("exposure_id healpix29", Int, false),
                ("dataset band name", Text, false),
                ("instrument input_version", Text, true),
                ("ra dec time", Float, false),
                ("mjd_utc exposure_s depth obs_x obs_y obs_z", Float, true),
                ("corners", Floats, true),
                ("cells", Ints, false),
                ("used", Bool, false),
            ],
            Table::Sources => &[
                ("dataset band", Text, false),
                ("source_id healpix29", Int, false),
                ("ra dec epoch", Float, false),
                ("ra_err dec_err pm_ra pm_dec pm_ra_err pm_dec_err parallax parallax_err ref_flux ref_flux_err", Float, true),
            ],
            Table::Measurements => &[
                ("dataset", Text, false),
                ("source_id", Int, false),
                ("band", Text, false),
                ("time", Float, false),
                ("flux flux_err", Float, true),
                ("flag", Short, false),
                ("exposure_id", Int, true),
            ],
            Table::Detections => &[
                ("dataset band", Text, false),
                ("exposure_id healpix29", Int, false),
                ("ra dec time snr", Float, false),
                ("ra_err dec_err mjd_utc flux flux_err", Float, true),
                ("event_id", Int, true),
                ("forced", Bool, false),
                ("flag", Short, false),
            ],
            Table::Events => &[
                ("event_id healpix29", Int, false),
                ("dataset band search kind", Text, false),
                ("source_id", Int, true),
                ("ra dec time_start time_peak time_end snr", Float, false),
                ("ra_err dec_err duration baseline amplitude amplitude_err rate_ra rate_dec vet_score", Float, true),
                ("n_points", Short, false),
                ("params vet_status vet_reasons run_path native_id", Text, true),
            ],
            Table::Objects => &[
                ("object_id source_id", Int, false),
                ("dataset band relation", Text, false),
                ("separation", Float, true),
                ("probability", Float, false),
            ],
            Table::Links => &[
                ("link_id", Int, false),
                ("hypothesis", Text, false),
                ("n_members", Short, false),
                ("score expected_false orbit_time orbit_x orbit_y orbit_z orbit_vx orbit_vy orbit_vz", Float, true),
                ("params", Text, true),
            ],
            Table::LinkMembers => &[
                ("link_id", Int, false),
                ("event_id source_id exposure_id", Int, true),
                ("dataset", Text, true),
                ("time", Float, false),
                ("ra dec residual weight", Float, true),
            ],
        }
    }

    pub fn fields(self) -> Vec<Field> {
        let list = |t| DataType::List(Arc::new(Field::new_list_field(t, true)));
        let kind = |k| match k {
            Text => DataType::Utf8,
            Float => DataType::Float64,
            Int => DataType::Int64,
            Short => DataType::Int32,
            Bool => DataType::Boolean,
            Floats => list(DataType::Float64),
            Ints => list(DataType::Int64),
        };
        self.columns().iter().flat_map(|&(names, k, null)| names.split(' ').map(move |n| (n, k, null))).map(|(n, k, null)| Field::new(n, kind(k), null)).collect()
    }

    pub fn schema(self) -> Arc<Schema> {
        Arc::new(Schema::new(self.fields()))
    }

    /// A batch of this table from named columns. Columns that may be null can be left out, and extra ones are kept.
    pub fn batch(self, columns: Vec<(&str, ArrayRef)>) -> Result<RecordBatch> {
        let rows = columns.first().context("no columns")?.1.len();
        let mut fields = self.fields();
        let known = fields.len();
        for (n, a) in &columns {
            if !fields.iter().any(|f| f.name() == n) {
                fields.push(Field::new(*n, a.data_type().clone(), true));
            }
        }
        let mut out = Vec::new();
        for (i, f) in fields.iter().enumerate() {
            let mut given = columns.iter().filter(|(n, _)| n == f.name());
            let a = match given.next() {
                Some((_, a)) => a.clone(),
                None => {
                    ensure!(i < known && f.is_nullable(), "{}: column {} is missing", self.name(), f.name());
                    new_null_array(f.data_type(), rows)
                }
            };
            ensure!(given.next().is_none(), "{}: column {} is given twice", self.name(), f.name());
            out.push(a);
        }
        let b = RecordBatch::try_new(Arc::new(Schema::new(fields)), out).with_context(|| format!("table {}", self.name()))?;
        self.check(&b)?;
        Ok(b)
    }

    /// Whether a batch follows the layout: every column there, of the right type, null only where allowed, never NaN,
    /// and within physical domain bounds.
    pub fn check(self, b: &RecordBatch) -> Result<()> {
        for f in self.fields() {
            let c = b.column_by_name(f.name()).with_context(|| format!("{}: column {} is missing", self.name(), f.name()))?;
            ensure!(c.data_type() == f.data_type(), "{}: column {} is {} instead of {}", self.name(), f.name(), c.data_type(), f.data_type());
            ensure!(f.is_nullable() || c.null_count() == 0, "{}: column {} has nulls", self.name(), f.name());
            if let Some(c) = c.as_primitive_opt::<Float64Type>() {
                ensure!(c.iter().flatten().all(f64::is_finite), "{}: column {} has NaN or infinity; missing values are null", self.name(), f.name());
            } else if let Some(list) = c.as_list_opt::<i32>() {
                for row in list.iter().flatten() {
                    if let Some(vals) = row.as_primitive_opt::<Float64Type>() {
                        ensure!(
                            vals.iter().flatten().all(f64::is_finite),
                            "{}: column {} has NaN or infinity in list elements; missing values are null",
                            self.name(),
                            f.name()
                        );
                    }
                }
            }
        }
        if let Some(dec) = b.column_by_name("dec").and_then(|c| c.as_primitive_opt::<Float64Type>()) {
            ensure!(dec.iter().flatten().all(|d| (-90.0..=90.0).contains(&d)), "{}: column dec out of [-90, 90]", self.name());
        }
        if self == Table::Events {
            let start = b.column_by_name("time_start").context("events: column time_start is missing")?.as_primitive_opt::<Float64Type>().context("events: time_start is not float64")?;
            let end = b.column_by_name("time_end").context("events: column time_end is missing")?.as_primitive_opt::<Float64Type>().context("events: time_end is not float64")?;
            for (s, e) in start.iter().zip(end.iter()) {
                if let (Some(s), Some(e)) = (s, e) {
                    ensure!(s <= e, "events: time_start ({s}) > time_end ({e})");
                }
            }
        }
        if self == Table::Objects {
            let prob = b.column_by_name("probability").context("objects: column probability is missing")?.as_primitive_opt::<Float64Type>().context("objects: probability is not float64")?;
            ensure!(prob.iter().flatten().all(|p| (0.0..=1.0).contains(&p)), "objects: probability out of [0, 1]");
        }
        Ok(())
    }

    /// The order that every version has written. Files from before 2 January 2027, such as those of the full Gaia run, leave the rows of
    /// one place or object in any order in the tables whose key was then a single column.
    pub fn first_sort_key(self) -> &'static [&'static str] {
        match self {
            Table::Measurements | Table::LinkMembers => self.sort_key(),
            _ => &self.sort_key()[..1],
        }
    }

    /// Whether the batch is already in non-decreasing order of `keys`.
    pub fn is_sorted(self, b: &RecordBatch, keys: &[&str]) -> Result<bool> {
        if b.num_rows() <= 1 {
            return Ok(true);
        }
        let key = keys.iter().map(|n| Ok(SortColumn { values: b.column_by_name(n).with_context(|| format!("no column {n}"))?.clone(), options: None }));
        let order = lexsort_to_indices(&key.collect::<Result<Vec<_>>>()?, None)?;
        Ok(order.values().windows(2).all(|w| w[0] < w[1]))
    }

    /// Whether the first row of `curr` sorts at or after the last row of `prev` by `keys`.
    pub fn is_sorted_after(self, prev: &RecordBatch, curr: &RecordBatch, keys: &[&str]) -> Result<bool> {
        if prev.num_rows() == 0 || curr.num_rows() == 0 {
            return Ok(true);
        }
        let mut cols = Vec::with_capacity(keys.len());
        for n in keys {
            let a = prev.column_by_name(n).with_context(|| format!("no column {n}"))?.slice(prev.num_rows() - 1, 1);
            let b = curr.column_by_name(n).with_context(|| format!("no column {n}"))?.slice(0, 1);
            let joined = arrow::compute::concat(&[a.as_ref(), b.as_ref()])?;
            cols.push(SortColumn { values: joined, options: None });
        }
        let order = lexsort_to_indices(&cols, None)?;
        Ok(order.value(0) == 0)
    }

    /// The rows in the table's order.
    pub fn sorted(self, b: &RecordBatch) -> Result<RecordBatch> {
        let key = self.sort_key().iter().map(|n| Ok(SortColumn { values: b.column_by_name(n).with_context(|| format!("no column {n}"))?.clone(), options: None }));
        let order = lexsort_to_indices(&key.collect::<Result<Vec<_>>>()?, None)?;
        if order.values().windows(2).all(|w| w[0] < w[1]) {
            return Ok(b.clone());
        }
        let columns = b.columns().iter().map(|c| Ok(take(c, &order, None)?)).collect::<Result<_>>()?;
        Ok(RecordBatch::try_new(b.schema(), columns)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::*;
    use arrow::array::{Float64Builder, Int64Builder, ListBuilder};

    fn rows(time: Vec<f64>) -> Vec<(&'static str, ArrayRef)> {
        let n = time.len();
        vec![
            ("dataset", same("test", n)),
            ("source_id", i64s((0..n as i64).rev())),
            ("band", same("r", n)),
            ("time", f64s(time)),
            ("flag", i32s(vec![0; n])),
        ]
    }

    #[test]
    fn fills_optional_columns_and_refuses_bad_ones() {
        let t = Table::Measurements;
        let b = t.batch(rows(vec![1.0, 2.0])).unwrap();
        assert_eq!(b.column_by_name("flux").unwrap().null_count(), 2);
        assert_eq!(ids(&t.sorted(&b).unwrap(), "source_id").unwrap(), [0, 1]);
        assert!(t.batch(rows(vec![1.0, f64::NAN])).is_err());
        let mut short = rows(vec![1.0]);
        short.remove(0);
        assert!(t.batch(short).is_err());
        let mut wrong = rows(vec![1.0]);
        wrong[1].1 = i32s([1]);
        assert!(t.batch(wrong).is_err());
        let mut nan = rows(vec![1.0]);
        nan.push(("flux", Arc::new(arrow::array::Float64Array::from(vec![f64::NAN]))));
        assert!(t.batch(nan).is_err());
        let mut extra = rows(vec![1.0]);
        extra.push(("mine", i32s([5])));
        assert_eq!(flags(&t.batch(extra).unwrap(), "mine").unwrap(), [5]);
    }

    #[test]
    fn validates_lists_domains_and_deterministic_sort_keys() {
        // List<Float64> inner NaN rejected; null inner element allowed and decoded as NaN.
        let mut bad_corners = ListBuilder::new(Float64Builder::new());
        bad_corners.values().append_value(1.0);
        bad_corners.values().append_value(f64::NAN);
        bad_corners.append(true);
        let exp = |dec: f64, corners: ArrayRef| {
            Table::Exposures.batch(vec![
                ("exposure_id", i64s([1])),
                ("healpix29", i64s([10])),
                ("dataset", same("t", 1)),
                ("band", same("r", 1)),
                ("name", same("n", 1)),
                ("ra", f64s([10.0])),
                ("dec", f64s([dec])),
                ("time", f64s([1.0])),
                ("corners", corners),
                ("cells", i64_lists([&[4i64][..]])),
                ("used", bools([true])),
            ])
        };
        assert!(exp(0.0, Arc::new(bad_corners.finish())).is_err());
        assert!(exp(90.5, f64_lists([&[1.0, 2.0][..]])).is_err());
        assert!(exp(-90.5, f64_lists([&[1.0, 2.0][..]])).is_err());
        let ok_exp = exp(0.0, f64_lists([&[1.0, f64::NAN, 3.0][..]])).unwrap();
        let corners = f64_rows(&ok_exp, "corners").unwrap();
        assert_eq!(corners[0][0], 1.0);
        assert!(corners[0][1].is_nan());
        assert_eq!(corners[0][2], 3.0);

        // i64_rows rejects inner nulls.
        let mut bad_cells = ListBuilder::new(Int64Builder::new());
        bad_cells.values().append_value(4);
        bad_cells.values().append_null();
        bad_cells.append(true);
        let cell_batch = RecordBatch::try_from_iter([("cells", Arc::new(bad_cells.finish()) as ArrayRef)]).unwrap();
        assert!(i64_rows(&cell_batch, "cells").is_err());

        // Events: time_start <= time_end enforced, negative snr allowed (dips).
        let ev = |ts: f64, te: f64, snr: f64| {
            Table::Events.batch(vec![
                ("event_id", i64s([1])),
                ("healpix29", i64s([1])),
                ("dataset", same("t", 1)),
                ("band", same("G", 1)),
                ("search", same("s", 1)),
                ("kind", same("dip", 1)),
                ("ra", f64s([1.0])),
                ("dec", f64s([1.0])),
                ("time_start", f64s([ts])),
                ("time_peak", f64s([ts])),
                ("time_end", f64s([te])),
                ("snr", f64s([snr])),
                ("n_points", i32s([3])),
            ])
        };
        assert!(ev(2.0, 3.0, -7.5).is_ok());
        assert!(ev(5.0, 4.0, 7.5).is_err());

        // Objects: probability in [0, 1].
        let obj = |p: f64| {
            Table::Objects.batch(vec![
                ("object_id", i64s([1])),
                ("source_id", i64s([10])),
                ("dataset", same("t", 1)),
                ("band", same("G", 1)),
                ("relation", same("match", 1)),
                ("probability", f64s([p])),
            ])
        };
        assert!(obj(0.0).is_ok() && obj(1.0).is_ok());
        assert!(obj(-0.01).is_err() && obj(1.01).is_err());

        // Deterministic tie-breaker sorting for Sources with equal healpix29.
        let src = Table::Sources.batch(vec![
            ("dataset", same("t", 3)),
            ("band", strings(["r", "g", "r"])),
            ("source_id", i64s([2, 2, 1])),
            ("healpix29", i64s([100, 100, 100])),
            ("ra", f64s([1.0, 1.0, 1.0])),
            ("dec", f64s([1.0, 1.0, 1.0])),
            ("epoch", f64s([2016.0, 2016.0, 2016.0])),
        ]).unwrap();
        assert!(!Table::Sources.is_sorted(&src, Table::Sources.sort_key()).unwrap());
        // A file of an earlier version, which sorted by place only, still passes `photdata check`.
        assert!(Table::Sources.is_sorted(&src, Table::Sources.first_sort_key()).unwrap());
        let sorted = Table::Sources.sorted(&src).unwrap();
        assert!(Table::Sources.is_sorted(&sorted, Table::Sources.sort_key()).unwrap());
        assert_eq!(ids(&sorted, "source_id").unwrap(), [1, 2, 2]);
        assert_eq!(
            texts(&sorted, "band").unwrap(),
            [Some("r".into()), Some("g".into()), Some("r".into())]
        );
        assert!(Table::Sources.is_sorted_after(&sorted.slice(0, 2), &sorted.slice(2, 1), Table::Sources.sort_key()).unwrap());
        assert!(!Table::Sources.is_sorted_after(&sorted.slice(2, 1), &sorted.slice(0, 1), Table::Sources.sort_key()).unwrap());
    }

    /// The document is what other people build on, so it has to name every column.
    #[test]
    fn the_document_lists_every_column() {
        let doc = include_str!("../../../docs/photometry-format.md");
        for t in Table::ALL {
            let head = if matches!(t, Table::Links | Table::LinkMembers) { format!("\n| {} | type", t.name()) } else { format!("\n## {}\n", t.name()) };
            let part = &doc[doc.find(&head).unwrap_or_else(|| panic!("{} is not in the document", t.name())) + head.len()..];
            let mut listed: Vec<(String, String, bool)> = Vec::new();
            for l in part.lines().skip_while(|l| !l.starts_with("| ---")).skip(1).take_while(|l| l.starts_with('|')) {
                let c: Vec<&str> = l.split(" |").map(|c| c.trim_start_matches('|').trim()).collect();
                listed.extend(c[0].split(", ").map(|n| (n.to_string(), c[1].to_string(), c[2] == "yes")));
            }
            let mut have: Vec<(String, String, bool)> = t.fields().iter().map(|f| {
                let kind = match f.data_type() {
                    DataType::List(i) if i.data_type() == &DataType::Int64 => "list of int64".to_string(),
                    DataType::List(_) => "list of float64".to_string(),
                    DataType::Utf8 => "string".to_string(),
                    DataType::Boolean => "bool".to_string(),
                    k => k.to_string().to_lowercase(),
                };
                (f.name().clone(), kind, f.is_nullable())
            }).collect();
            listed.sort();
            have.sort();
            assert_eq!(listed, have, "{}", t.name());
        }
    }
}
