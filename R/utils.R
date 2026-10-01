#' @export
update.tidyvpcobj <- function(object, ...) {
  args <- list(...)
  for (i in names(args)) {
    object[[i]] <- args[[i, exact = TRUE]]
  }
  object
}

#' Run Shiny app for tidyvpc
#'
#' Use this function to run Shiny application to parameterize VPC from a GUI and generate corresponding tidyvpc code to derive VPC.
#'
#' @title runShinyVPC
#' @seealso \href{https://github.com/jameswcraig/shiny-vpc/blob/master/README.md/}{Shiny-VPC GitHub}
#' @export

runShinyVPC <- function() {
  packagesCRAN <- c(
    "remotes",
    "shiny",
    "backports",
    "DT",
    "ggplot2",
    "rlang",
    "shinyAce",
    "shinydashboard",
    "shinydashboardPlus",
    "shinyjs",
    "shinycssloaders",
    "shinyWidgets"
  )
  cat(
    "In order to run Shiny VPC, the following packages are required: ",
    paste0("\n", packagesCRAN)
  )
  ANSWER <- readline(
    "Enter y/n to install any missing packages and run Shiny VPC: "
  )
  if (substr(ANSWER, 1, 1) == "y") {
    cat("Installing Packages...")
    for (i in packagesCRAN) {
      if (system.file(package = i) == "") {
        install.packages(i)
      }
    }
    if (system.file(package = "shinymeta") == "") {
      remotes::install_github("rstudio/shinymeta")
    }
    shiny::runGitHub("shiny-vpc", "jameswcraig")
  } else {
    cat("Required packages must be installed to execute runShinyVPC()")
  }

  # }
  #
  # if (length(setdiff(packagesCRAN, rownames(find.package()))) > 0) {
  #   showPrompt(title = "R will install the following packages to run Shiny VPC:", message = print(setdiff(packagesCRAN, rownames(find.package()))), default = NULL)
  #   install.packages(setdiff(packagesCRAN, rownames(find.package())))
  # }
  #
  # if(!is.element("shinymeta", installed.packages()[,1])) {
  #   if (requireNamespace("remotes", quietly = TRUE)) {
  #     remotes::install_github("rstudio/shinymeta")
  #   }
  # }
  #
  # if (requireNamespace("shiny", quietly = TRUE)) {
  # shiny::runGitHub("shiny-vpc", "jameswcraig")
  # }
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

# Function to calculate SD for dependent variables at each independent variable bin:
sdX <- function(data = data, y = y, by = x) {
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
