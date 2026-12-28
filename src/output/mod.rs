//! Output formatting and destinations.

pub(crate) mod format;

pub mod sink;
pub use sink::TextSink;

pub(crate) mod writer;
