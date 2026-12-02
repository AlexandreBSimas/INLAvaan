test_that("scientific covariance predicate permits PSD structural blocks but rejects invalid support",{
  expect_true(scientific_covariance_ok(diag(c(0,1,2))))
  expect_true(scientific_covariance_ok(matrix(1,2,2)))
  expect_false(scientific_covariance_ok(diag(c(-1,2))))
  expect_false(scientific_covariance_ok(matrix(c(0,.1,.1,1),2)))
  C<-gcp_to_corr(c(2,2),3,c(2L,6L))
  expect_true(scientific_covariance_ok(C))
  C[1,3]<-C[3,1]<-0
  expect_false(scientific_covariance_ok(C))
})
