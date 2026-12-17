//! HTTP request handlers for the HGVS web service

pub mod convert;
pub mod effect;
pub mod health;
pub mod info;
pub mod liftover;
pub mod normalize;
pub mod parse;
mod tx_position;
pub mod validate;
pub mod vcf_convert;

/// Map a blocking-task failure to the service's HTTP error response.
fn blocking_task_error(
    error: tokio::task::JoinError,
) -> (
    axum::http::StatusCode,
    axum::response::Json<crate::service::types::ErrorResponse>,
) {
    log::error!("Service blocking task failed: {error}");
    let error =
        crate::service::types::ServiceError::InternalError("Processing task failed".to_string());
    (
        axum::http::StatusCode::INTERNAL_SERVER_ERROR,
        axum::response::Json(error.to_response()),
    )
}

#[cfg(test)]
mod tests {
    #[tokio::test]
    async fn blocking_task_diagnostics_are_not_public() {
        let failure = tokio::task::spawn_blocking(|| panic!("private reference directory"))
            .await
            .expect_err("the task panics");
        let (status, axum::response::Json(response)) = super::blocking_task_error(failure);
        assert_eq!(status, axum::http::StatusCode::INTERNAL_SERVER_ERROR);
        assert_eq!(response.message, "Internal error: Processing task failed");
        assert_eq!(response.error, "internal_error");
        assert_eq!(response.details, None);
    }
}
