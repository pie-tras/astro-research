//! What the viewer needs to know about an event, whatever file it came from.
//!
//! Pixel positions are 0-based with integer values at pixel centres, so the first pixel covers
//! -0.5 to 0.5. They are in the frame of the reference image; cutouts say where they sit in it. Rows count upwards on screen, as in FITS viewers.

use crate::image::Image;
use anyhow::Result;
use std::path::PathBuf;

/// One row of the event list. Kept small so that very long lists stay cheap.
#[derive(Clone, Debug)]
pub struct Event {
    pub id: String,
    pub kind: String,
    pub dataset: String,
    /// Primary band in which the event was detected (e.g. "G", "F146"), if single-band.
    pub band: Option<String>,
    /// Store table `event_id` when opened via `--store`, so saved labels join back to `Table::Events`.
    pub store_event_id: Option<i64>,
    /// Store table `dataset` name (e.g. "gaia_dr4", "roman_1083") when opened via `--store`.
    pub store_dataset: Option<String>,
    /// Automated vetting verdict from the pipeline (e.g. "pass", "review", "reject"), if present.
    pub vet_status: Option<String>,
    pub ra: f64,
    pub dec: f64,
    pub significance: f64,
    /// Unit of `Epoch::flux`, used as the axis label.
    pub flux_label: String,
    /// Flux of the reference in the same unit: 1 for relative fluxes, 0 for difference fluxes.
    pub baseline: f64,
    /// Name of the time scale of `Epoch::mjd`, such as "UTC" or "TDB".
    pub time_scale: String,
    pub sky: Option<SkyFrame>,
}

/// Orientation and scale of the pixel grid at the event.
#[derive(Clone, Copy, Debug)]
pub struct SkyFrame {
    pub arcsec_per_pixel: f64,
    /// Unit vectors in pixel coordinates (x right, y up).
    pub north: [f64; 2],
    pub east: [f64; 2],
}

/// One measurement of an event, with the rings that produced it.
#[derive(Clone, Debug)]
pub struct Epoch {
    pub mjd: f64,
    pub band: String,
    pub flux: f64,
    pub flux_err: f64,
    /// Significance of the change since the reference.
    pub snr: f64,
    /// Why the photometry marked this measurement as unreliable, if it did.
    pub problem: Option<String>,
    /// This epoch is part of the detection.
    pub detected: bool,
    pub x: f64,
    pub y: f64,
    pub rings: Rings,
    /// Images in the order of `Plane::ALL`.
    pub images: [Option<ImageKey>; 3],
}

impl Epoch {
    pub fn usable(&self) -> bool {
        self.problem.is_none() && self.flux.is_finite()
    }
}

/// Radii in pixels.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rings {
    pub aperture: f64,
    pub annulus_in: f64,
    pub annulus_out: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Plane {
    Reference,
    Science,
    Difference,
}

impl Plane {
    pub const ALL: [Plane; 3] = [Plane::Reference, Plane::Science, Plane::Difference];
    pub fn name(self) -> &'static str {
        match self {
            Plane::Reference => "Reference",
            Plane::Science => "Science",
            Plane::Difference => "Difference",
        }
    }
}

/// Identifies an image to its source. Events that share a frame should share the key, so that the
/// frame is opened only once.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ImageKey {
    pub file: PathBuf,
    pub hdu: String,
    pub plane: usize,
}

/// Where events come from. A new file format needs only this.
pub trait EventSource: Send + Sync {
    fn title(&self) -> String;
    fn events(&self) -> &[Event];
    /// Measurements of one event, in time order. Called when the event is selected.
    fn epochs(&self, event: usize) -> Result<Vec<Epoch>>;
    /// Opens a frame. Called on a worker thread.
    fn image(&self, key: &ImageKey) -> Result<Image>;
    /// Default sidecar path for persisting human vetting verdicts for `event`, if backed by a directory.
    fn labels_path(&self, _event: usize) -> Option<PathBuf> {
        None
    }
    /// All default sidecar paths that may hold existing verdicts for this source.
    fn all_labels_paths(&self) -> Vec<PathBuf> {
        let mut paths = Vec::new();
        for i in 0..self.events().len() {
            if let Some(p) = self.labels_path(i)
                && !paths.contains(&p)
            {
                paths.push(p);
            }
        }
        paths
    }
}
