test_that("tutor_events keeps its documented layout", {
  expect_identical(names(tutor_events), c("child", "session", "step", "order", "event", "time",
                                          "vocabulary", "age"))
  expect_identical(nrow(tutor_events), 40073L)
  expect_identical(sort(unique(tutor_events$child)), seq_len(200L))
  expect_s3_class(tutor_events$time, "POSIXct")
  expect_false(anyNA(tutor_events))
  expect_setequal(tutor_events$event, c("Attempt", "Right", "Wrong", "Praise", "Hint", "Question",
                                        "Order", "Reassure", "Disprove", "SkipOffer", "Quit"))
  expect_setequal(tutor_events$vocabulary, c("high", "low"))
  expect_setequal(tutor_events$age, c(6L, 7L))
})

test_that("each child has one vocabulary group and one age, and the high and 7 groups do better", {
  attributes <- unique(tutor_events[c("child", "vocabulary", "age")])
  expect_identical(nrow(attributes), 200L)
  steps <- unique(tutor_events[c("step", "child", "vocabulary", "age")])
  wrong_steps <- unique(subset(tutor_events, event == "Wrong")$step)
  steps$solved <- !steps$step %in% wrong_steps
  by_vocabulary <- tapply(steps$solved, steps$vocabulary, mean)
  by_age <- tapply(steps$solved, steps$age, mean)
  expect_gt(by_vocabulary[["high"]], by_vocabulary[["low"]] + 0.1)
  expect_gt(by_age[["7"]], by_age[["6"]] + 0.1)
})

test_that("each step lies in one session and the events of a child are in time order", {
  step_sessions <- tapply(tutor_events$session, tutor_events$step, \(s) length(unique(s)))
  expect_true(all(step_sessions == 1L))
  in_order <- tapply(as.numeric(tutor_events$time), tutor_events$child, \(t) !is.unsorted(t))
  expect_true(all(in_order))
  positions <- tapply(tutor_events$order, tutor_events$child, \(o) identical(o, seq_along(o)))
  expect_true(all(positions))
})
