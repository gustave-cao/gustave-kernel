//! Errors of the STEP reader and writer.

use kernel_api::KernelError;
use thiserror::Error;

/// Result alias of this crate.
pub type StepResult<T> = Result<T, StepError>;

/// Errors reported while reading or writing STEP data. Never a panic: every malformed
/// input ends up here.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum StepError {
    /// The exchange structure is not well-formed (lexical or syntactic error).
    #[error("syntax error at line {line}: {message}")]
    Syntax {
        /// 1-based line number.
        line: u32,
        /// What is wrong.
        message: String,
    },
    /// A configured limit (file size, instance count, nesting depth…) was exceeded.
    #[error("limit exceeded: {0}")]
    Limit(String),
    /// An entity instance is referenced but not defined.
    #[error("instance #{0} is referenced but not defined")]
    Dangling(u64),
    /// An entity instance does not have the expected type or attributes.
    #[error("instance #{id}: {message}")]
    Semantic {
        /// Instance id.
        id: u64,
        /// What is wrong.
        message: String,
    },
    /// Nothing usable was found (e.g. no solid in the file).
    #[error("{0}")]
    Empty(String),
    /// Invalid writer input (non-closed mesh, non-finite coordinates…).
    #[error("invalid input: {0}")]
    Input(String),
}

impl StepError {
    pub(crate) fn syntax(line: u32, message: impl Into<String>) -> Self {
        StepError::Syntax {
            line,
            message: message.into(),
        }
    }
}

impl From<StepError> for KernelError {
    fn from(e: StepError) -> Self {
        match e {
            StepError::Limit(m) => KernelError::LimitExceeded(m),
            StepError::Input(m) => KernelError::InvalidShape(m),
            other => KernelError::Format(format!("STEP: {other}")),
        }
    }
}
