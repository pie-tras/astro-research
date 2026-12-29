//! What the viewer needs to know about a group of events that one object may have caused.

use anyhow::Result;

/// One row of the list of groups.
#[derive(Clone, Debug)]
pub struct Link {
    pub id: String,
    /// What was tested, such as "Unknown orbit".
    pub kind: String,
    pub members: usize,
    pub score: f64,
    /// Chance groups this good expected in the whole search.
    pub expected_false: Option<f64>,
}

/// One event of a group.
#[derive(Clone, Debug)]
pub struct Member {
    /// Star or detection.
    pub name: String,
    pub mjd: f64,
    /// ICRS degrees.
    pub ra: f64,
    pub dec: f64,
    /// Observed minus predicted place, mas east and north.
    pub residual: Option<[f64; 2]>,
    /// Its size, for sources that save nothing else.
    pub distance: Option<f64>,
    /// How far off the place may be, mas.
    pub sigma: Option<f64>,
    /// Row of `Detail::curves`.
    pub curve: Option<usize>,
    /// Event in the event list, to open its images.
    pub event: Option<usize>,
}

#[derive(Clone, Debug, Default)]
pub struct Curve {
    pub name: String,
    /// Relative flux.
    pub points: Vec<CurvePoint>,
    /// What the hypothesis predicts, as time and flux.
    pub model: Vec<[f64; 2]>,
}

#[derive(Clone, Copy, Debug)]
pub struct CurvePoint {
    pub mjd: f64,
    pub flux: f64,
    pub flux_err: f64,
    pub member: bool,
}

#[derive(Clone, Debug, Default)]
pub struct Detail {
    /// Results worth reading first, as name and value.
    pub facts: Vec<(String, String)>,
    pub members: Vec<Member>,
    /// Predicted path, as time, ra and dec.
    pub path: Vec<[f64; 3]>,
    pub curves: Vec<Curve>,
    /// The curves show the same moment, so they belong on one graph.
    pub overlay: bool,
}

/// Where groups come from.
pub trait LinkSource: Send + Sync {
    fn links(&self) -> &[Link];
    /// Everything about one group. Called when it is selected.
    fn detail(&self, link: usize) -> Result<Detail>;
}
