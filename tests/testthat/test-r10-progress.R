# R10: test the newly locked presentation behavior without a numerical refit.
test_that("stage timing alignment respects display width and message handlers", {
  withr::local_options(list(cli.width = 80L, cli.num_colors = 1L))
  emit_stage <- function(text, ok = TRUE) {
    msgs <- character()
    withCallingHandlers(
      progress_done(progress_new(TRUE), text, 0.1, ok = ok),
      message = function(m) {
        msgs <<- c(msgs, cli::ansi_strip(sub("\n$", "", conditionMessage(m))))
        invokeRestart("muffleMessage")
      }
    )
    expect_length(msgs, 1L)
    msgs[[1L]]
  }
  a <- emit_stage("Found mode")
  b <- emit_stage("Computed posterior marginals")
  # Count display cells, not Unicode code points or bytes.
  prefix_width <- function(x) cli::ansi_nchar(sub("\\[[^[]*\\]$", "", x), type = "width")
  expect_equal(prefix_width(a), prefix_width(b))
  expect_equal(progress_text_width(), if (cli::is_utf8_output()) 44L else 50L)
  long <- paste(rep("long", 20L), collapse = " ")
  expect_true(grepl(paste0(long, " ["), emit_stage(long, FALSE), fixed = TRUE))
  withr::local_options(list(cli.width = 40L))
  expect_match(emit_stage("Found mode"), "Found mode \\[")
  expect_silent(suppressMessages(progress_done(progress_new(TRUE), "Muted", 0.1)))
  expect_silent(progress_done(progress_new(FALSE), "Silent", 0.1))
})

test_that("muffling is condition based and does not suppress scientific warnings", {
  seen<-FALSE
  withCallingHandlers(
    suppressMessages(progress_done(progress_new(TRUE),"Muted stage",0.1)),
    message=function(m) seen<<-TRUE)
  expect_false(seen)
  expect_warning(suppressMessages(warning("scientific warning")),
    "scientific warning")
})
