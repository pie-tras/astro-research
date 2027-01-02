//! Build and read Arrow columns. Missing numbers are null in files and NaN in memory.

use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, BooleanArray, Float64Array, Float64Builder, Int32Array, Int64Array, Int64Builder, ListBuilder, RecordBatch, StringArray};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int32Type, Int64Type};
use std::sync::Arc;

/// Anything not finite is written as null.
pub fn f64s(v: impl IntoIterator<Item = f64>) -> ArrayRef {
    Arc::new(v.into_iter().map(|x| x.is_finite().then_some(x)).collect::<Float64Array>())
}
pub fn i32s(v: impl IntoIterator<Item = i32>) -> ArrayRef {
    Arc::new(Int32Array::from_iter_values(v))
}
pub fn i64s(v: impl IntoIterator<Item = i64>) -> ArrayRef {
    Arc::new(Int64Array::from_iter_values(v))
}
pub fn i64_opt(v: impl IntoIterator<Item = Option<i64>>) -> ArrayRef {
    Arc::new(v.into_iter().collect::<Int64Array>())
}
pub fn bools(v: impl IntoIterator<Item = bool>) -> ArrayRef {
    Arc::new(v.into_iter().map(Some).collect::<BooleanArray>())
}
pub fn strings<S: AsRef<str>>(v: impl IntoIterator<Item = S>) -> ArrayRef {
    Arc::new(StringArray::from_iter_values(v))
}
pub fn string_opt<S: AsRef<str>>(v: impl IntoIterator<Item = Option<S>>) -> ArrayRef {
    Arc::new(v.into_iter().collect::<StringArray>())
}
/// The same text in every row.
pub fn same(s: &str, n: usize) -> ArrayRef {
    strings(std::iter::repeat_n(s, n))
}
/// An empty list is written as null; non-finite elements become null elements.
pub fn f64_lists<'a>(v: impl IntoIterator<Item = &'a [f64]>) -> ArrayRef {
    let mut b = ListBuilder::new(Float64Builder::new());
    for l in v {
        for &x in l {
            b.values().append_option(x.is_finite().then_some(x));
        }
        b.append(!l.is_empty());
    }
    Arc::new(b.finish())
}
pub fn i64_lists<'a>(v: impl IntoIterator<Item = &'a [i64]>) -> ArrayRef {
    let mut b = ListBuilder::new(Int64Builder::new());
    for l in v {
        b.values().append_slice(l);
        b.append(true);
    }
    Arc::new(b.finish())
}

fn get(b: &RecordBatch, name: &str, kind: &DataType) -> Result<ArrayRef> {
    let c = b.column_by_name(name).with_context(|| format!("no column {name}"))?;
    let out = cast(c, kind).with_context(|| format!("column {name} has the wrong type"))?;
    ensure!(out.null_count() == c.null_count(), "column {name} has values that do not fit");
    Ok(out)
}

/// Numbers, with NaN for null.
pub fn numbers(b: &RecordBatch, name: &str) -> Result<Vec<f64>> {
    let c = get(b, name, &DataType::Float64)?;
    let c = c.as_primitive::<Float64Type>();
    Ok(if c.null_count() == 0 { c.values().to_vec() } else { c.iter().map(|x| x.unwrap_or(f64::NAN)).collect() })
}
/// As [`numbers`], all NaN if there is no such column.
pub fn numbers_or_nan(b: &RecordBatch, name: &str) -> Result<Vec<f64>> {
    if b.column_by_name(name).is_some() { numbers(b, name) } else { Ok(vec![f64::NAN; b.num_rows()]) }
}
pub fn integers(b: &RecordBatch, name: &str) -> Result<Vec<Option<i64>>> {
    Ok(get(b, name, &DataType::Int64)?.as_primitive::<Int64Type>().iter().collect())
}
/// Integers that may not be null.
pub fn ids(b: &RecordBatch, name: &str) -> Result<Vec<i64>> {
    let c = get(b, name, &DataType::Int64)?;
    ensure!(c.null_count() == 0, "column {name} has nulls");
    Ok(c.as_primitive::<Int64Type>().values().to_vec())
}
pub fn flags(b: &RecordBatch, name: &str) -> Result<Vec<i32>> {
    let c = get(b, name, &DataType::Int32)?;
    ensure!(c.null_count() == 0, "column {name} has nulls");
    Ok(c.as_primitive::<Int32Type>().values().to_vec())
}
pub fn texts(b: &RecordBatch, name: &str) -> Result<Vec<Option<String>>> {
    Ok(get(b, name, &DataType::Utf8)?.as_string::<i32>().iter().map(|v| v.map(String::from)).collect())
}
pub fn truths(b: &RecordBatch, name: &str) -> Result<Vec<bool>> {
    Ok(get(b, name, &DataType::Boolean)?.as_boolean().iter().map(|v| v == Some(true)).collect())
}
/// Lists of numbers, empty for null or if there is no such column. Null list elements become NaN.
pub fn f64_rows(b: &RecordBatch, name: &str) -> Result<Vec<Vec<f64>>> {
    let Some(c) = b.column_by_name(name) else { return Ok(vec![Vec::new(); b.num_rows()]) };
    let c = c.as_list_opt::<i32>().with_context(|| format!("column {name} is not a list"))?;
    c.iter()
        .map(|v| match v {
            None => Ok(Vec::new()),
            Some(v) => {
                let a = v.as_primitive_opt::<Float64Type>().context("not a list of float64")?;
                Ok(if a.null_count() == 0 {
                    a.values().to_vec()
                } else {
                    a.iter().map(|x| x.unwrap_or(f64::NAN)).collect()
                })
            }
        })
        .collect()
}
pub fn i64_rows(b: &RecordBatch, name: &str) -> Result<Vec<Vec<i64>>> {
    let c = b.column_by_name(name).with_context(|| format!("no column {name}"))?;
    let c = c.as_list_opt::<i32>().with_context(|| format!("column {name} is not a list"))?;
    c.iter()
        .map(|v| match v {
            None => Ok(Vec::new()),
            Some(v) => {
                let a = v.as_primitive_opt::<Int64Type>().context("not a list of int64")?;
                ensure!(a.null_count() == 0, "column {name} has null list elements");
                Ok(a.values().to_vec())
            }
        })
        .collect()
}
