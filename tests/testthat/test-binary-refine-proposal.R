test_that("weighted t refinement preserves defense and improves training objective", {
  set.seed(877)
  target <- binary_t_mixture(rbind(c(-2,0),c(2,1)),
      list(diag(2),matrix(c(2,.4,.4,1),2)),c(.35,.65),7)
  x <- target$draw(3000L)
  p <- binary_t_mixture(rbind(c(0,0),c(-1,0),c(1,0)),
      list(5*diag(2),diag(2),diag(2)),c(.2,.4,.4),7)
  w <- rexp(nrow(x)); w<-w/sum(w)
  a <- binary_refine_t_proposal(x,w,p,max_iter=20L)
  expect_equal(a$centers[1,],p$centers[1,],tolerance=1e-14)
  expect_identical(a$covs[[1]],p$covs[[1]])
  expect_equal(a$weights[1],p$weights[1],tolerance=1e-14)
  expect_true(all(diff(a$training$objective)>=0))
  expect_gte(sum(w*a$logq_batch(x)),sum(w*p$logq_batch(x))-1e-10)
  expect_true(all(is.finite(a$logq_batch(x))))
  expect_equal(sum(a$weights),1,tolerance=1e-14)
})
