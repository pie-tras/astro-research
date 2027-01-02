# Photdata Sidecar Index (`_index.parquet`)

Each table directory in a `photdata` store may contain a sidecar index file:

```
<table>/_index.parquet
```

Because the file name starts with `_`, `Store::files` ignores it automatically. Existing readers that do not know about `_index.parquet` continue working unchanged.

## Schema

One row per data file `<table>/<dataset>/<section>.parquet`, sorted by `(dataset, section, rel_path)`:

| Column | Type | Nullable | Description |
| --- | --- | --- | --- |
| `dataset` | string | no | Dataset directory name |
| `section` | string | no | Section file stem |
| `rel_path` | string | no | Path relative to `<table>/` (`/`-separated) |
| `row_count` | int64 | no | Total rows in the file |
| `byte_size` | int64 | no | File size in bytes |
| `healpix29_min`, `healpix29_max` | int64 | yes | Order-29 nested HEALPix bounds |
| `time_min`, `time_max` | float64 | yes | Finite `time` bounds |
| `source_id_min`, `source_id_max` | int64 | yes | `source_id` bounds |
| `event_id_min`, `event_id_max` | int64 | yes | `event_id` bounds |
| `exposure_id_min`, `exposure_id_max` | int64 | yes | `exposure_id` bounds |
| `object_id_min`, `object_id_max` | int64 | yes | `object_id` bounds |
| `link_id_min`, `link_id_max` | int64 | yes | `link_id` bounds |

Bounds are computed from Parquet row-group statistics when complete, falling back to a single-column scan only when row-group statistics are missing for a non-all-null row group.

## Query Pruning

* **`Store::read(..., only)`**: when `only` filters on `healpix29`, `source_id`, `event_id`, `exposure_id`, `object_id`, or `link_id` and `_index.parquet` exists, files whose `[min, max]` bounds do not overlap the requested IDs are skipped. Files on disk that are not yet listed in `_index.parquet` are kept conservatively. Within each opened file, row groups and Parquet page indexes (`ColumnIndex` / `OffsetIndex`) prune pages before decoding.
* **`Store::read_cone`**: covers the sky cone with nested HEALPix order-29 ranges via `cdshealpix::nested::cone_coverage_approx`, prunes candidate files via `healpix29_min..=healpix29_max`, and filters rows by exact spherical separation.
* **`coverage::exposures_at`**: prunes `exposures` files by `time_min..=time_max` when `time_range` is supplied (avoiding spatial pruning on center `healpix29` so wide-field exposures are never missed), then filters by `Exposure::covers`.

## CLI

```sh
# Rebuild _index.parquet for all tables in the store
photdata -s data/store index

# Rebuild _index.parquet for one table
photdata -s data/store index --table sources

# Verify layout, sort order, and index freshness
photdata -s data/store check --check-index

# Verify layout and sort order, then rebuild indexes
photdata -s data/store check --rebuild-index
```

A file written after the index is always read, so an old index costs time but never hides rows. Run `index` again after an import.
`check` accepts files from before 2 January 2027, such as those of the full Gaia run, and says that they are sorted by place only.
