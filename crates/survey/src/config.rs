//! `run.toml`: the settings that decide what the results are. How fast to work (cores, downloads,
//! disk) is given on the command line instead, since it may differ on every start.

use anyhow::{Result, ensure};
use gaiaphot::vet;
use serde::{Deserialize, Serialize};

/// Raise when the same settings and input give different results than before.
pub const RESULTS_VERSION: u32 = 1;

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Config {
    pub period: Period,
    pub events: Events,
    pub save: Save,
    pub checks: Checks,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub fmax: f64,
    pub samples_per_peak: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Events {
    pub gap: f64,
    pub side: usize,
    pub max_width: usize,
    pub min_outside: usize,
    pub threshold: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Save {
    pub stars: bool,
    pub curves: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Checks {
    pub fake_one_in: u64,
    pub window: usize,
    pub min_dips_found: f64,
    pub min_periods_found: f64,
    pub max_events_per_million_points: f64,
    pub max_passed_per_million_points: f64,
}

/// What `survey init` writes.
pub const DEFAULT: &str = include_str!("default.toml");

impl Config {
    pub fn parse(text: &str) -> Result<Config> {
        let c: Config = toml::from_str(text)?;
        let e = &c.events;
        ensure!(e.max_width > 0 && e.min_outside > 0, "events.max_width and events.min_outside must be at least 1");
        ensure!(e.gap > 0.0 && e.threshold > 0.0, "events.gap and events.threshold must be positive");
        ensure!(c.period.fmax >= 0.0 && c.period.samples_per_peak > 0.0, "period: fmax must not be negative, and samples_per_peak must be positive");
        ensure!(c.checks.window > 0, "checks.window must be at least 1");
        Ok(c)
    }

    /// Identifies everything that shapes a section's results. A section made with another recipe is
    /// out of date. The checks are left out, because they only watch.
    pub fn recipe(&self) -> String {
        let all = serde_json::json!({
            "results": RESULTS_VERSION, "vet": [vet::VERSION.to_string(), format!("{:?}", vet::Limits::default())], "tables": [crate::tables::VERSION.to_string(), photdata::FORMAT_VERSION.to_string()],
            "period": self.period, "events": self.events, "save": self.save,
        });
        let hash = all.to_string().bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3));
        format!("{hash:016x}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recipe_follows_the_results_only() {
        let a = Config::parse(DEFAULT).unwrap();
        let mut b = a.clone();
        b.checks.window += 1;
        assert_eq!(a.recipe(), b.recipe());
        b.events.threshold += 1.0;
        assert_ne!(a.recipe(), b.recipe());
    }

    #[test]
    fn misspelled_settings_are_refused() {
        assert!(Config::parse(&DEFAULT.replace("threshold", "treshold")).is_err());
    }
}
