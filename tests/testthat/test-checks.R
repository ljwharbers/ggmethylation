test_that(".check_number accepts a single number in range and returns it", {
  expect_identical(.check_number(3, "x"), 3)
  expect_identical(.check_number(0, "x", min = 0), 0)
  expect_identical(.check_number(0.5, "x", min = 0, max = 1), 0.5)
})

test_that(".check_number rejects non-numbers, vectors, NA and out-of-range values", {
  expect_error(.check_number("3", "x"), "`x` must be a single number\\.")
  expect_error(.check_number(c(1, 2), "x"), "`x` must be a single number")
  expect_error(.check_number(NA_real_, "x"), "`x` must be a single number")
  expect_error(.check_number(NULL, "x"), "`x` must be a single number")
  expect_error(.check_number(-1, "x", min = 0), "`x` must be a single number >= 0\\.")
  expect_error(.check_number(2, "x", max = 1), "`x` must be a single number <= 1\\.")
  expect_error(.check_number(2, "x", min = 0, max = 1),
               "`x` must be a single number in \\[0, 1\\]\\.")
})

test_that(".check_number handles infinite values and whole numbers", {
  expect_error(.check_number(Inf, "x"), "`x` must be a single number")
  expect_identical(.check_number(Inf, "x", allow_inf = TRUE), Inf)
  expect_identical(.check_number(4, "x", whole = TRUE), 4L)
  expect_identical(.check_number(Inf, "x", whole = TRUE, allow_inf = TRUE), Inf)
  # Beyond the integer range the value stays a double instead of becoming NA
  expect_identical(.check_number(1e10, "x", whole = TRUE), 1e10)
  expect_identical(.check_number(-1e10, "x", whole = TRUE), -1e10)
  expect_error(.check_number(2.5, "x", min = 1, whole = TRUE),
               "`x` must be a single whole number >= 1\\.")
})

test_that(".check_flag accepts only a single TRUE or FALSE", {
  expect_true(.check_flag(TRUE, "f"))
  expect_false(.check_flag(FALSE, "f"))
  expect_error(.check_flag(NA, "f"), "`f` must be TRUE or FALSE\\.")
  expect_error(.check_flag(c(TRUE, FALSE), "f"), "`f` must be TRUE or FALSE")
  expect_error(.check_flag("yes", "f"), "`f` must be TRUE or FALSE")
  expect_error(.check_flag(1, "f"), "`f` must be TRUE or FALSE")
})

test_that(".check_string accepts only a single non-empty string", {
  expect_identical(.check_string("a", "s"), "a")
  expect_error(.check_string("", "s"), "`s` must be a single non-empty character string")
  expect_error(.check_string(NA_character_, "s"), "`s` must be a single")
  expect_error(.check_string(c("a", "b"), "s"), "`s` must be a single")
  expect_error(.check_string(1, "s"), "`s` must be a single")
})

test_that(".check_character accepts a non-empty character vector", {
  expect_identical(.check_character(c("m", "h"), "x"), c("m", "h"))
  expect_identical(.check_character("+", "x", choices = c("+", "-")), "+")
  expect_identical(.check_character(c("-", "+"), "x", choices = c("+", "-")), c("-", "+"))
})

test_that(".check_character rejects other types, NAs, empty strings and other values", {
  msg = "`x` must be a non-empty character vector without NAs or empty strings\\."
  expect_error(.check_character(character(0), "x"), msg)
  expect_error(.check_character(NULL, "x"), msg)
  expect_error(.check_character(c("m", NA), "x"), msg)
  expect_error(.check_character(c("m", ""), "x"), msg)
  expect_error(.check_character(1, "x"), msg)
  expect_error(.check_character(factor("m"), "x"), msg)
  choice_msg = "`x` must be one or more of \"\\+\", \"-\"\\."
  expect_error(.check_character("x", "x", choices = c("+", "-")), choice_msg)
  expect_error(.check_character(character(0), "x", choices = c("+", "-")), choice_msg)
  expect_error(.check_character(c("+", NA), "x", choices = c("+", "-")), choice_msg)
})

test_that(".check_character with allow_null passes NULL and says so on error", {
  expect_null(.check_character(NULL, "x", allow_null = TRUE))
  expect_error(.check_character(character(0), "x", allow_null = TRUE),
               "`x` must be NULL or a non-empty character vector")
  expect_error(.check_character("x", "x", choices = c("+", "-"), allow_null = TRUE),
               "`x` must be NULL or one or more of \"\\+\", \"-\"\\.")
})

test_that(".check_colours accepts names and hex codes and keeps names", {
  expect_identical(.check_colours("red", "col", n = 1L), "red")
  cols = c("+" = "#4393C3", "-" = "#D6604D")
  expect_identical(.check_colours(cols, "col"), cols)
})

test_that(".check_colours rejects invalid colours, NAs and wrong lengths", {
  expect_error(.check_colours("notacolour", "col"),
               "`col` contains invalid colour\\(s\\): notacolour\\.")
  expect_error(.check_colours(c("red", NA), "col"), "`col` must be a character vector")
  expect_error(.check_colours(1, "col"), "`col` must be a character vector")
  expect_error(.check_colours(character(0), "col"), "`col` must be a character vector")
  expect_error(.check_colours(c("red", "blue"), "col", n = 1L),
               "`col` must be a single colour")
})
