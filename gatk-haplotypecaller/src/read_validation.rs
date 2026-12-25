//! Mapped-read sanity checks for user BAM fields (lengths / coordinates).

#![warn(clippy::unwrap_used, clippy::expect_used)]

use gatk_common::{GatkError, GatkResult};

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use gatk_common::GatkError;

    #[test]
    fn malformed_read_empty_bases_class_and_message() {
        let err = validate_mapped_read_sanity(0, 0, 10, 12).unwrap_err();
        match err {
            GatkError::Algorithm { message, .. } => assert!(message.contains("empty read bases")),
            other => panic!("expected Read error, got {other:?}"),
        }
    }

    #[test]
    fn malformed_read_qual_len_mismatch_class_and_message() {
        let err = validate_mapped_read_sanity(10, 9, 10, 20).unwrap_err();
        match err {
            GatkError::Algorithm { message, .. } => {
                assert!(message.contains("base/quality length mismatch"))
            }
            other => panic!("expected Read error, got {other:?}"),
        }
    }
}
