//! Viewer for detected events: the image around each one, the photometry rings that were used and
//! the light curve. New file formats implement [`model::EventSource`].
pub mod app;
mod curve;
mod fits;
mod frames;
mod gpu;
pub mod image;
pub mod labels;
pub mod link_demo;
mod link_view;
pub mod links;
pub mod model;
mod panels;
pub mod run;
pub mod stored;
pub mod synthetic;
mod theme;
mod view;
