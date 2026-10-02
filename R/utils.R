#' @export
update.tidyvpcobj <- function(object, ...) {
  args <- list(...)
  for (i in names(args)) {
    object[[i]] <- args[[i, exact = TRUE]]
  }
  object
}

.isCensored <- function(obs) {
  if (!is.null(obs$blq) && any(obs$blq)) {
    ret <- TRUE
  } else if (!is.null(obs$alq) && any(obs$alq)) {
    ret <- TRUE
  } else {
    ret <- FALSE
  }

  ret
}

# A finite limit has been declared (censoring()/observed()), whether or not
# an observed record is flagged as censored.
.lloqDeclared <- function(obs) {
  !is.null(obs$lloq) && any(is.finite(obs$lloq))
}
.uloqDeclared <- function(obs) {
  !is.null(obs$uloq) && any(is.finite(obs$uloq))
}

# Censoring rules apply: a record is flagged, or a limit is declared.
.censoringActive <- function(obs) {
  .isCensored(obs) || .lloqDeclared(obs) || .uloqDeclared(obs)
}

# Function to calculate SD for dependent variables at each independent variable bin:
sdX <- function(data, y, by) {
  data %>%
    group_by(across(all_of(by))) %>%
    summarise(across(all_of(y), ~ sd(.), .names = "SD"))
}

# Function to calculate logarithm with protection against negative numbers:
log_protected <- function(x) {
  ifelse(x < 1E-5, log(1E-4), log(x))
}

# data.table modifies by reference and the verbs return `update(o, ...)`, which
# copies only the list: o$obs, o$sim, ... are shared with the input object. A
# verb that writes to a component (`:=`, `set*()`) first takes its own copy of
# that component with this helper. `what` names the components; missing ones
# are skipped, and a list of data.tables (strat.split) is copied element-wise.
.own <- function(o, what) {
  for (nm in what) {
    x <- o[[nm]]
    if (data.table::is.data.table(x)) {
      o[[nm]] <- data.table::copy(x)
    } else if (is.list(x)) {
      o[[nm]] <- lapply(x, data.table::copy)
    }
  }
  o
}

# Line width argument for ggplot2 geoms: ggplot2 3.4.0 renamed `size` to
# `linewidth` for lines. Older versions (still in use) ignore `linewidth`, and
# newer ones deprecate `size`, so pick the name the installed version expects.
.lw <- function(width) {
  if (utils::packageVersion("ggplot2") >= "3.4.0") {
    list(linewidth = width)
  } else {
    list(size = width)
  }
}
