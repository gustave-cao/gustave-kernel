//! Typed errors returned by kernel operations.

use thiserror::Error;

/// Result alias used throughout the kernel interface.
pub type KResult<T> = Result<T, KernelError>;

/// Errors a kernel backend (or the shared helpers) can report.
///
/// Errors are always recoverable: a backend must never panic on user input.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum KernelError {
    /// The planar profile is not usable (open loop, self-intersection, hole outside…).
    #[error("invalid profile: {0}")]
    InvalidProfile(String),
    /// The backend does not implement this operation or option.
    #[error("unsupported by backend `{backend}`: {what}")]
    Unsupported {
        /// Backend name.
        backend: String,
        /// Description of the unsupported operation or option.
        what: String,
    },
    /// The input is geometrically degenerate (zero distance, zero angle, parallel direction…).
    #[error("degenerate input: {0}")]
    Degenerate(String),
    /// An invalid parameter value (NaN, negative tolerance, out of range…).
    #[error("invalid parameter: {0}")]
    InvalidParameter(String),
    /// A blend (fillet, chamfer) cannot be built on one edge of the selection: the size
    /// is too large there, or the edge geometry does not allow it. `edge` is the
    /// persistent name of the failing edge, so that callers can point at it.
    #[error("invalid parameter: {message}")]
    BlendFailed {
        /// Persistent name of the edge (`EdgeId` text).
        edge: String,
        /// Explanation (English).
        message: String,
    },
    /// A boolean operation could not produce a valid solid.
    #[error("boolean operation failed: {0}")]
    BooleanFailed(String),
    /// The operation produced an empty solid.
    #[error("the result is empty")]
    EmptyResult,
    /// A shape failed a validity check.
    #[error("invalid shape: {0}")]
    InvalidShape(String),
    /// Reading or writing an exchange format failed.
    #[error("format error: {0}")]
    Format(String),
    /// A configured resource limit (size, count) was exceeded.
    #[error("limit exceeded: {0}")]
    LimitExceeded(String),
    /// Underlying I/O error (stringified to keep the error `Clone`).
    #[error("i/o error: {0}")]
    Io(String),
}

impl From<std::io::Error> for KernelError {
    fn from(e: std::io::Error) -> Self {
        KernelError::Io(e.to_string())
    }
}

impl KernelError {
    /// Convenience constructor for [`KernelError::Unsupported`].
    pub fn unsupported(backend: impl Into<String>, what: impl Into<String>) -> Self {
        KernelError::Unsupported {
            backend: backend.into(),
            what: what.into(),
        }
    }

    /// Returns `true` for [`KernelError::Unsupported`].
    pub fn is_unsupported(&self) -> bool {
        matches!(self, KernelError::Unsupported { .. })
    }
}
