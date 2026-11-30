#!/usr/bin/env Rscript
# House rule: assignment is `=`, not `<-`.
#
# Usage (from the repository root):
#   Rscript tools/check_assignment.R [path ...]
#
# Checks every .R file under the given files or directories (default: R and
# tests). Prints file:line for each `<-`, `->` or `->>` that is not allowed
# and exits with status 1 if there is any.
#
# The one exception is an assignment that is itself an argument of a call,
# e.g. `expect_warning(x <- f())` or `f(n = x <- 2)`, where `=` would pass a
# named argument instead. An assignment anywhere else (a function body, a
# `test_that()` block, an `if ()` condition, inside parentheses or brackets)
# is flagged. `<<-` is allowed: `=` cannot replace it.
#
# lintr's assignment_linter(operator = "=") cannot express this rule: it
# skips every assignment nested anywhere inside a call's arguments, which
# includes whole `test_that({ ... })` blocks and `lapply(x, function(i) {...})`
# bodies.

args = commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) args = c("R", "tests")

files = unlist(lapply(args, function(p) {
  if (dir.exists(p)) {
    list.files(p, pattern = "\\.[Rr]$", recursive = TRUE, full.names = TRUE)
  } else if (file.exists(p)) {
    p
  } else {
    stop("Not found: ", p, call. = FALSE)
  }
}))

check_file = function(f) {
  pd = utils::getParseData(parse(f, keep.source = TRUE), includeText = TRUE)
  ops = pd[pd$token %in% c("LEFT_ASSIGN", "RIGHT_ASSIGN") &
             pd$text != "<<-", , drop = FALSE]
  if (nrow(ops) == 0L) return(character(0))
  bad = vapply(seq_len(nrow(ops)), function(i) {
    assign_expr = ops$parent[i]
    outer_id = pd$parent[pd$id == assign_expr]
    # Children of the enclosing expression, in source order
    kids = pd[pd$parent == outer_id, , drop = FALSE]
    kids = kids[order(kids$line1, kids$col1), , drop = FALSE]
    # A call is `expr '(' args ')'`: the first child is the function
    # expression and the second the opening parenthesis. The assignment
    # must be one of the arguments, not the function expression itself.
    is_call = nrow(kids) >= 2L && kids$token[1L] == "expr" &&
      kids$token[2L] == "'('"
    !(is_call && kids$id[1L] != assign_expr)
  }, logical(1L))
  ops = ops[bad, , drop = FALSE]
  sprintf("%s:%d:%d: use `=` for assignment, not `%s`",
          f, ops$line1, ops$col1, ops$text)
}

hits = unlist(lapply(files, check_file))
if (length(hits) > 0L) {
  writeLines(hits)
  cat(sprintf(
    "\n%d assignment(s) with `<-`/`->`. The house rule is `=`; `<-` is only ",
    length(hits)
  ), "allowed as an argument of a call, e.g. `expect_warning(x <- f())`.\n",
  sep = "")
  quit(status = 1L)
}
cat(sprintf("Assignment check: %d file(s), no `<-` outside call arguments.\n",
            length(files)))
