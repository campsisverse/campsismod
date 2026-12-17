#_______________________________________________________________________________
#----                             ini block                                 ----
#_______________________________________________________________________________

format_nlmixr_value <- function(value, fix = FALSE) {
  if (length(value) > 1) {
    value <- paste0("c(", paste0(as.character(value), collapse = ", "), ")")
  } else {
    value <- as.character(value)
  }
  if (fix) {
    value <- paste0("fix(", value, ")")
  }
  return(value)
}

append_nlmixr_label <- function(line, label) {
  if (is.na(label)) {
    return(line)
  }
  return(paste0(line, "; label(", encodeString(label, quote = "\""), ")"))
}

check_nlmixr_theta_bounds <- function(theta, value) {
  lower <- if (is.na(theta@min)) -Inf else theta@min
  upper <- if (is.na(theta@max)) Inf else theta@max
  name <- theta %>% get_name_in_model()
  if (lower >= upper) {
    stop(sprintf("THETA '%s': min (%s) must be lower than max (%s)", name, format(lower), format(upper)))
  }
  if (value < lower || value > upper) {
    stop(sprintf(
      "THETA '%s': value (%s) must be within its bounds [%s, %s]",
      name,
      format(value),
      format(lower),
      format(upper)
    ))
  }
  return(invisible(TRUE))
}

#' Get the nlmixr2 initial value of a THETA, including its bounds.
#'
#' The THETA \code{min} and \code{max} slots are exported as lower and upper
#' bounds: \code{c(min, value)}, \code{c(min, value, max)} or
#' \code{c(-Inf, value, max)}.
#'
#' @param theta THETA parameter
#' @param value THETA value
#' @return single character string, e.g. \code{c(0, 0.2, 1)}
#' @keywords internal
format_nlmixr_theta <- function(theta, value) {
  if (is.na(theta@min) && is.na(theta@max)) {
    return(format_nlmixr_value(value, fix = theta@fix))
  }
  check_nlmixr_theta_bounds(theta, value)
  lower <- if (is.na(theta@min)) -Inf else theta@min
  values <- if (is.na(theta@max)) c(lower, value) else c(lower, value, theta@max)
  return(format_nlmixr_value(values, fix = theta@fix))
}

#' Get the nlmixr2 initial value of a mu-referenced THETA, on the log scale.
#'
#' The value and the bounds are log-transformed: \code{log(value)},
#' \code{c(log(min), log(value))}, \code{c(log(min), log(value), log(max))} or
#' \code{c(-Inf, log(value), log(max))}. A \code{min} lower than or equal to 0
#' is dropped, since it gives no constraint on the log scale.
#'
#' @param theta THETA parameter
#' @param value THETA value, strictly positive
#' @return single character string, e.g. \code{log(3)}
#' @keywords internal
format_nlmixr_mu_theta <- function(theta, value) {
  check_nlmixr_theta_bounds(theta, value)
  log_of <- function(x) paste0("log(", as.character(x), ")")
  has_lower <- !is.na(theta@min) && theta@min > 0
  has_upper <- !is.na(theta@max)
  values <- log_of(value)
  if (has_upper) {
    values <- c(if (has_lower) log_of(theta@min) else "-Inf", values, log_of(theta@max))
  } else if (has_lower) {
    values <- c(log_of(theta@min), values)
  }
  return(format_nlmixr_value(values, fix = theta@fix))
}

#' Get the THETA lines of the nlmixr2 ini block.
#'
#' @param model Campsis model
#' @param used names of the variables used in the model code
#' @param mu_refs mu-referenced THETAs, see \code{\link{nlmixr_mu_references}}
#' @return character vector
#' @keywords internal
nlmixr_ini_theta <- function(model, used, mu_refs = list()) {
  values <- rxode_params(model)
  theta_names <- names(values)
  missing <- theta_names[is.na(values)]
  if (length(missing) > 0) {
    stop(sprintf("THETA(s) %s must have a value to be exported to nlmixr2", paste0(missing, collapse = ", ")))
  }
  mu_refs_by_theta <- mu_refs %>% purrr::set_names(mu_refs %>% purrr::map_chr(~ .x$theta))
  lines <- character(0)
  for (i in seq_along(theta_names)) {
    mu_ref <- mu_refs_by_theta[[theta_names[i]]]
    name <- if (is.null(mu_ref)) theta_names[i] else mu_ref$mu
    if (!name %in% used) {
      next
    }
    theta <- model@parameters %>% get_by_index(Theta(index = i))
    value <- if (is.null(mu_ref)) {
      format_nlmixr_theta(theta, value = values[[i]])
    } else {
      format_nlmixr_mu_theta(theta, value = values[[i]])
    }
    lines <- c(lines, append_nlmixr_label(paste0(name, " <- ", value), theta@label))
  }
  return(lines)
}

#' Split a variance-covariance matrix into diagonal blocks.
#'
#' A block spans from its first index up to the last index having a non-zero
#' covariance with any element of the block.
#'
#' @param matrix symmetric matrix
#' @return list of integer vectors (indexes of each block)
#' @keywords internal
get_matrix_blocks <- function(matrix) {
  blocks <- list()
  size <- nrow(matrix)
  start <- 1L
  while (start <= size) {
    end <- start
    i <- start
    while (i <= end) {
      end <- max(end, which(matrix[i, ] != 0))
      i <- i + 1L
    }
    blocks <- c(blocks, list(seq.int(start, end)))
    start <- end + 1L
  }
  return(blocks)
}

#' Get the OMEGA lines of the nlmixr2 ini block.
#'
#' Diagonal OMEGAs give \code{ETA_X ~ var}, OMEGA blocks give
#' \code{ETA_X + ETA_Y ~ c(var_x, covar_xy, var_y)} (lower triangle). A block
#' is fixed when all its diagonal OMEGAs are fixed. Blocks where no ETA is used
#' are dropped.
#'
#' @param model Campsis model
#' @param used names of the variables used in the model code
#' @return character vector
#' @keywords internal
nlmixr_ini_omega <- function(model, used) {
  matrix <- rxode_matrix(model, type = "omega")
  if (nrow(matrix) == 0) {
    return(character(0))
  }
  diag_omegas <- (model@parameters %>% select("omega"))@list %>% purrr::keep(is_diag)
  fixed <- rep(FALSE, nrow(matrix))
  fixed[diag_omegas %>% purrr::map_int(~ .x@index)] <- diag_omegas %>% purrr::map_lgl(~ .x@fix)

  lines <- character(0)
  for (block in get_matrix_blocks(matrix)) {
    sub_matrix <- matrix[block, block, drop = FALSE]
    if (!any(rownames(sub_matrix) %in% used)) {
      next
    }
    lhs <- paste0(rownames(sub_matrix), collapse = " + ")
    values <- sub_matrix[upper.tri(sub_matrix, diag = TRUE)]
    lines <- c(lines, paste0(lhs, " ~ ", format_nlmixr_value(values, fix = all(fixed[block]))))
  }
  return(lines)
}

get_statement_expressions <- function(statement) {
  if (is(statement, "endpoint")) {
    return(c(statement@variable, statement@lhs, statement@rhs))
  } else if (is(statement, "equation")) {
    return(c(statement@lhs, statement@rhs))
  } else if (is(statement, "if_statement")) {
    return(c(statement@condition, get_statement_expressions(statement@equation)))
  } else if (is(statement, "unknown_statement")) {
    return(statement@line)
  }
  return(character(0))
}

#' Get all variable-like tokens used in the model code and in the
#' compartment properties.
#'
#' @param model Campsis model
#' @return character vector of unique tokens
#' @keywords internal
get_model_tokens <- function(model) {
  expressions <- model@model@list %>%
    purrr::map(~ .x@statements@list %>% purrr::map(get_statement_expressions)) %>%
    unlist()
  expressions <- c(expressions, model@compartments@properties@list %>% purrr::map_chr(~ .x@rhs))
  tokens <- regmatches(expressions, gregexpr("[A-Za-z_][A-Za-z0-9_]*", expressions)) %>%
    unlist()
  return(unique(tokens))
}

#' Get the nlmixr2 ini block.
#'
#' THETAs are exported as fixed effects (\code{THETA_X <- value}), with their
#' \code{min} and \code{max} as estimation bounds (\code{THETA_X <- c(min, value, max)}),
#' and OMEGAs as between-subject variabilities (\code{ETA_X ~ variance}). OMEGA
#' bounds are not exported. SIGMAs are not
#' exported: residual variability is described by the endpoints in the model
#' block, their THETAs holding the standard deviations. Parameters that are not
#' used in the model code are dropped with a warning, since nlmixr2 rejects
#' them.
#'
#' Mu-referenced THETAs (\code{MU_X=log(TVX)}, see
#' \code{\link{nlmixr_mu_references}}) are exported on the log scale under the
#' name of their mu-reference: \code{MU_X <- log(value)}.
#'
#' @param model Campsis model
#' @return character vector, one line per parameter
#' @export
nlmixr_ini <- function(model) {
  mu_ref <- nlmixr_apply_mu_references(model)
  used <- get_model_tokens(mu_ref$model)
  lines <- c(
    nlmixr_ini_theta(model, used = used, mu_refs = mu_ref$refs),
    nlmixr_ini_omega(model, used = used)
  )
  declared <- c(names(rxode_params(model)), rownames(rxode_matrix(model, type = "omega")))
  exported <- unlist(regmatches(lines, gregexpr("[A-Za-z_][A-Za-z0-9_]*", lines)))
  exported_mu_thetas <- mu_ref$refs %>%
    purrr::keep(~ .x$mu %in% exported) %>%
    purrr::map_chr(~ .x$theta)
  dropped <- setdiff(declared, c(exported, exported_mu_thetas))
  if (length(dropped) > 0) {
    warning(sprintf(
      "Parameter(s) %s are not used in the model code and are not exported to nlmixr2.",
      paste0(dropped, collapse = ", ")
    ))
  }
  return(lines)
}

#_______________________________________________________________________________
#----                            model block                                ----
#_______________________________________________________________________________

#' Get the nlmixr2 residual error line of an endpoint.
#'
#' @param endpoint endpoint
#' @return single character string, e.g. \code{CONC ~ add(THETA_ADD)}
#' @keywords internal
nlmixr_endpoint <- function(endpoint) {
  add <- sprintf("add(THETA_%s)", endpoint@theta_add)
  prop <- sprintf("prop(THETA_%s)", endpoint@theta_prop)
  # combined2() is explicit so that the model does not depend on the addProp control setting
  rhs <- switch(
    endpoint@error_model,
    additive = add,
    proportional = prop,
    combined1 = paste(add, prop, "combined1()", sep = " + "),
    combined2 = paste(add, prop, "combined2()", sep = " + "),
    stop(sprintf("Unknown error model '%s'", endpoint@error_model))
  )
  return(paste0(endpoint@variable, " ~ ", rhs))
}

get_endpoints <- function(model) {
  return(
    model@model@list %>%
      purrr::map(~ .x@statements@list %>% purrr::keep(~ is(.x, "endpoint"))) %>%
      purrr::flatten()
  )
}

#' Check the SIGMAs before export to nlmixr2.
#'
#' @param model Campsis model
#' @return the EPS names that are not attached to any endpoint
#' @keywords internal
check_nlmixr_sigmas <- function(model) {
  sigmas <- (model@parameters %>% select("sigma"))@list %>% purrr::keep(is_diag)
  eps_names <- sigmas %>% purrr::map_chr(~ .x %>% get_name_in_model())
  endpoint_eps <- get_endpoints(model) %>% purrr::map_chr(~ paste0("EPS_", .x@sigma))

  for (sigma in sigmas[eps_names %in% endpoint_eps]) {
    variance <- (sigma %>% standardise())@value
    if (is.na(variance) || abs(variance - 1) > sqrt(.Machine$double.eps)) {
      warning(sprintf(
        "SIGMA '%s' has a variance of %s: nlmixr2 assumes a unit variance, this variance is ignored.",
        sigma %>% get_name_in_model(),
        format(variance)
      ))
    }
  }

  unused <- setdiff(eps_names, endpoint_eps)
  if (length(unused) > 0) {
    warning(sprintf(
      paste0(
        "SIGMA(s) %s are not attached to any endpoint and can't be exported to nlmixr2: ",
        "they are replaced by 0 in the model code. Please use Endpoint() to define residual error models."
      ),
      paste0(unused, collapse = ", ")
    ))
  }
  return(unused)
}

#' Get the nlmixr2 model block.
#'
#' The code is generated with the rxode2 exporter. Compartment names are kept
#' as is and endpoints are written using the nlmixr2 residual error syntax
#' (\code{add()}, \code{prop()}, \code{combined1()}, \code{combined2()}).
#' Mu-referenced parameters are rewritten following the nlmixr2 conventions,
#' see \code{\link{nlmixr_mu_references}}.
#'
#' @param model Campsis model
#' @return character vector, one line per statement
#' @export
nlmixr_code <- function(model) {
  unused_eps <- check_nlmixr_sigmas(model)
  model <- nlmixr_apply_mu_references(model)$model

  model@model@list <- model@model@list %>%
    purrr::map(function(record) {
      record@statements@list <- record@statements@list %>%
        purrr::map(function(statement) {
          if (is(statement, "endpoint")) {
            return(UnknownStatement(nlmixr_endpoint(statement), comment = statement@comment))
          }
          return(statement)
        })
      return(record)
    })

  code <- rxode_code(model)
  for (eps in unused_eps) {
    code <- code %>% replace_all(pattern = VariablePattern(eps), replacement = "0")
  }
  return(code)
}

#_______________________________________________________________________________
#----                           mu-referencing                              ----
#_______________________________________________________________________________

extract_nlmixr_tokens <- function(x) {
  return(unlist(regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*", x))))
}

deparse_nlmixr <- function(expr) {
  return(paste0(deparse(expr, width.cutoff = 500L), collapse = " "))
}

is_sum_call <- function(expr) {
  return(
    is.call(expr) &&
      length(expr) %in% c(2, 3) &&
      (identical(expr[[1]], as.name("+")) || identical(expr[[1]], as.name("-")))
  )
}

#' Flatten a sum into its signed terms.
#'
#' @param expr R expression (language object)
#' @param sign sign of the expression, 1 or -1
#' @return list of terms, each one being a list with a sign (1 or -1) and an expression
#' @keywords internal
flatten_nlmixr_sum <- function(expr, sign = 1) {
  if (is_sum_call(expr)) {
    right_sign <- if (identical(expr[[1]], as.name("+"))) sign else -sign
    if (length(expr) == 2) {
      return(flatten_nlmixr_sum(expr[[2]], right_sign))
    }
    return(c(flatten_nlmixr_sum(expr[[2]], sign), flatten_nlmixr_sum(expr[[3]], right_sign)))
  }
  return(list(list(sign = sign, expr = expr)))
}

build_nlmixr_sum <- function(terms) {
  expr <- NULL
  for (term in terms) {
    if (is.null(expr)) {
      expr <- if (term$sign > 0) term$expr else call("-", term$expr)
    } else {
      expr <- call(if (term$sign > 0) "+" else "-", expr, term$expr)
    }
  }
  return(expr)
}

#' Substitute a mu-reference by itself plus its covariate terms.
#'
#' When the mu-reference is a term of a sum, the covariate terms are inserted in
#' that sum (e.g. \code{exp(MU_CL + ETA_CL)} gives
#' \code{exp(MU_CL + THETA_WT * log(WT/70) + ETA_CL)}), so that nlmixr2 can
#' still detect the mu-referencing.
#'
#' @param expr R expression (language object)
#' @param mu name of the mu-reference
#' @param covariates covariate terms, see \code{\link{flatten_nlmixr_sum}}
#' @return the updated R expression
#' @keywords internal
substitute_nlmixr_mu_ref <- function(expr, mu, covariates) {
  mu_symbol <- as.name(mu)
  if (identical(expr, mu_symbol)) {
    return(build_nlmixr_sum(c(list(list(sign = 1, expr = mu_symbol)), covariates)))
  }
  if (!is.call(expr)) {
    return(expr)
  }
  if (is_sum_call(expr)) {
    terms <- list()
    for (term in flatten_nlmixr_sum(expr)) {
      if (identical(term$expr, mu_symbol)) {
        sign <- term$sign
        terms <- c(terms, list(term), covariates %>% purrr::map(~ list(sign = .x$sign * sign, expr = .x$expr)))
      } else {
        terms <- c(terms, list(list(sign = term$sign, expr = substitute_nlmixr_mu_ref(term$expr, mu, covariates))))
      }
    }
    return(build_nlmixr_sum(terms))
  }
  for (i in seq_along(expr)[-1]) {
    expr[[i]] <- substitute_nlmixr_mu_ref(expr[[i]], mu, covariates)
  }
  return(expr)
}

#' Get the flat list of the model statements, in order of appearance.
#'
#' @param model Campsis model
#' @return list of entries, each one being a list with the record index, the
#'  statement, the variable it assigns (if any) and the variables it reads
#' @keywords internal
get_nlmixr_statement_entries <- function(model) {
  entries <- list()
  for (record_index in seq_along(model@model@list)) {
    for (statement in model@model@list[[record_index]]@statements@list) {
      assigned <- character(0)
      if (is(statement, "endpoint")) {
        reads <- get_statement_expressions(statement)
      } else if (is(statement, "ode")) {
        reads <- statement@rhs
      } else if (is(statement, "equation")) {
        assigned <- trimws(statement@lhs)
        reads <- statement@rhs
      } else if (is(statement, "if_statement")) {
        assigned <- trimws(statement@equation@lhs)
        reads <- c(statement@condition, statement@equation@rhs)
      } else {
        reads <- get_statement_expressions(statement)
      }
      entry <- list(record = record_index, statement = statement, assigned = assigned, reads = extract_nlmixr_tokens(reads))
      entries <- c(entries, list(entry))
    }
  }
  return(entries)
}

is_plain_nlmixr_equation <- function(statement) {
  return(is(statement, "equation") && !is(statement, "ode") && !is(statement, "endpoint"))
}

get_nlmixr_property_reads <- function(model) {
  return(extract_nlmixr_tokens(model@compartments@properties@list %>% purrr::map_chr(~ .x@rhs)))
}

#' Detect the mu-referenced THETAs of a model.
#'
#' A THETA is mu-referenced when the model code contains a statement
#' \code{MU_X=log(TVX)}, optionally followed by covariate terms (e.g.
#' \code{MU_X=log(TVX) + THETA_WT*log(WT/70)}), where \code{TVX} is the THETA
#' itself or a typical value defined as \code{TVX=THETA_X}. The mu-reference is
#' then used in the model code, typically as \code{X=exp(MU_X + ETA_X)}.\cr
#' A THETA is only considered mu-referenced when the rewriting is exact: the
#' THETA (and its typical value) must be used only to define the mu-reference,
#' its value must be strictly positive and the mu-reference must be assigned
#' only once.
#'
#' @param model Campsis model
#' @return list of mu-references, each one being a list with the mu-reference
#'  name (\code{mu}), the THETA name (\code{theta}), the typical value name
#'  (\code{tv}, \code{NA} if the THETA is used directly), the indexes of the
#'  mu-reference and typical value statements in the flat list of statements
#'  (\code{entry}, \code{tv_entry}) and the covariate terms (\code{covariates})
#' @keywords internal
nlmixr_mu_references <- function(model) {
  values <- rxode_params(model)
  theta_names <- names(values)
  if (length(theta_names) == 0) {
    return(list())
  }
  eta_names <- rownames(rxode_matrix(model, type = "omega"))
  entries <- get_nlmixr_statement_entries(model)
  assigned <- unlist(entries %>% purrr::map(~ .x$assigned))
  property_reads <- get_nlmixr_property_reads(model)
  count_reads <- function(name, up_to = length(entries)) {
    count <- sum(entries[seq_len(up_to)] %>% purrr::map_int(~ sum(.x$reads == name)))
    if (up_to == length(entries)) {
      count <- count + sum(property_reads == name)
    }
    return(count)
  }
  is_read_by_endpoint <- function(name) {
    return(entries %>% purrr::some(~ is(.x$statement, "endpoint") && name %in% .x$reads))
  }
  # Index of the statement 'name=THETA_X' (single assignment) before the given entry, NA if not found
  find_theta_alias <- function(name, before) {
    if (sum(assigned == name) != 1) {
      return(NA_integer_)
    }
    for (k in seq_len(before - 1)) {
      statement <- entries[[k]]$statement
      if (is_plain_nlmixr_equation(statement) && trimws(statement@lhs) == name) {
        return(if (trimws(statement@rhs) %in% theta_names) k else NA_integer_)
      }
    }
    return(NA_integer_)
  }

  refs <- list()
  for (k in seq_along(entries)) {
    statement <- entries[[k]]$statement
    if (!is_plain_nlmixr_equation(statement)) {
      next
    }
    mu <- trimws(statement@lhs)
    if (sum(assigned == mu) != 1 || mu %in% c(theta_names, eta_names) || count_reads(mu) == 0) {
      next
    }
    expr <- tryCatch(str2lang(statement@rhs), error = function(e) NULL)
    if (is.null(expr)) {
      next
    }
    while (is.call(expr) && identical(expr[[1]], as.name("(")) && length(expr) == 2) {
      expr <- expr[[2]]
    }
    terms <- flatten_nlmixr_sum(expr)
    for (t in seq_along(terms)) {
      term <- terms[[t]]$expr
      is_log <- terms[[t]]$sign > 0 &&
        is.call(term) &&
        identical(term[[1]], as.name("log")) &&
        length(term) == 2 &&
        is.name(term[[2]])
      if (!is_log) {
        next
      }
      variable <- as.character(term[[2]])
      tv_entry <- NA_integer_
      if (variable %in% theta_names) {
        theta <- variable
        tv <- NA_character_
      } else {
        tv_entry <- find_theta_alias(variable, before = k)
        if (is.na(tv_entry)) {
          next
        }
        theta <- trimws(entries[[tv_entry]]$statement@rhs)
        tv <- variable
        # Typical value must only be used to define the mu-reference
        if (count_reads(tv) != 1 || count_reads(tv, up_to = k) != 1) {
          next
        }
      }
      # THETA must only be used to define the mu-reference (or its typical value)
      value <- values[[theta]]
      if (count_reads(theta) != 1 || is.na(value) || value <= 0) {
        next
      }
      covariates <- terms[-t]
      if (length(covariates) > 0 && is_read_by_endpoint(mu)) {
        next
      }
      ref <- list(mu = mu, theta = theta, tv = tv, entry = k, tv_entry = tv_entry, covariates = covariates)
      refs <- c(refs, list(ref))
      break
    }
  }
  return(refs)
}

#' Find the typical values defined as \code{TVX=THETA_X} that can be inlined.
#'
#' @param model Campsis model
#' @param exclude indexes of the statements to ignore (flat list of statements)
#' @return named character vector, the THETA names named by their typical value,
#'  with attribute \code{entries} holding the indexes of the statements to remove
#' @keywords internal
nlmixr_typical_value_aliases <- function(model, exclude = integer(0)) {
  theta_names <- names(rxode_params(model))
  entries <- get_nlmixr_statement_entries(model)
  assigned <- unlist(entries %>% purrr::map(~ .x$assigned))
  property_reads <- get_nlmixr_property_reads(model)
  aliases <- character(0)
  alias_entries <- integer(0)
  for (k in setdiff(seq_along(entries), exclude)) {
    statement <- entries[[k]]$statement
    if (!is_plain_nlmixr_equation(statement)) {
      next
    }
    tv <- trimws(statement@lhs)
    theta <- trimws(statement@rhs)
    if (!startsWith(tv, "TV") || !theta %in% theta_names || sum(assigned == tv) != 1) {
      next
    }
    read_before <- entries[seq_len(k)] %>% purrr::some(~ tv %in% .x$reads)
    read_after <- entries[-seq_len(k)] %>% purrr::keep(~ tv %in% .x$reads)
    read_by_endpoint <- read_after %>% purrr::some(~ is(.x$statement, "endpoint"))
    if (read_before || read_by_endpoint || (length(read_after) == 0 && !tv %in% property_reads)) {
      next
    }
    aliases[[tv]] <- theta
    alias_entries <- c(alias_entries, k)
  }
  attr(aliases, "entries") <- alias_entries
  return(aliases)
}

#' Rewrite the expressions of a statement.
#'
#' @param statement model statement
#' @param fun function applied on the expressions (character)
#' @param fun_unknown function applied on the unknown statements
#' @return the updated statement
#' @keywords internal
rewrite_nlmixr_statement <- function(statement, fun, fun_unknown = fun) {
  if (is(statement, "endpoint")) {
    return(statement)
  } else if (is(statement, "equation")) {
    statement@rhs <- fun(statement@rhs)
  } else if (is(statement, "if_statement")) {
    statement@condition <- fun(statement@condition)
    statement@equation@rhs <- fun(statement@equation@rhs)
  } else if (is(statement, "unknown_statement")) {
    statement@line <- fun_unknown(statement@line)
  }
  return(statement)
}

#' Remove the leading, trailing and consecutive line breaks.
#'
#' @param statements list of model statements
#' @return list of model statements
#' @keywords internal
remove_extra_line_breaks <- function(statements) {
  ret_value <- list()
  for (statement in statements) {
    if (is(statement, "line_break") && (length(ret_value) == 0 || is(ret_value[[length(ret_value)]], "line_break"))) {
      next
    }
    ret_value <- c(ret_value, list(statement))
  }
  if (length(ret_value) > 0 && is(ret_value[[length(ret_value)]], "line_break")) {
    ret_value <- ret_value[-length(ret_value)]
  }
  return(ret_value)
}

#' Rewrite the mu-referenced parameters according to the nlmixr2 conventions.
#'
#' nlmixr2 only detects mu-referencing when the log-transformed THETA is
#' estimated directly and appears with its ETA in the model code, e.g.
#' \code{KA=exp(MU_KA + ETA_KA)} with \code{MU_KA <- log(1)} in the ini block.
#' Therefore, for each mu-referenced THETA (see
#' \code{\link{nlmixr_mu_references}}):
#' \itemize{
#'   \item the statements \code{TVX=THETA_X} and \code{MU_X=log(TVX)} are removed,
#'   \item the covariate terms of \code{MU_X}, if any, are inserted where
#'     \code{MU_X} is used (e.g. \code{CL=exp(MU_CL + THETA_WT * log(WT/70) + ETA_CL)}).
#' }
#' When at least one THETA is mu-referenced, the other typical values defined
#' as \code{TVX=THETA_X} are inlined as well (e.g. \code{BIO=TVBIO} gives
#' \code{BIO=THETA_BIO}). Line breaks left over are cleaned up.
#'
#' @param model Campsis model
#' @return a list with the updated model (\code{model}) and the mu-references
#'  (\code{refs})
#' @keywords internal
nlmixr_apply_mu_references <- function(model) {
  refs <- nlmixr_mu_references(model)
  if (length(refs) == 0) {
    return(list(model = model, refs = refs))
  }
  tv_entries <- refs %>% purrr::map_int(~ .x$tv_entry)
  removed <- c(refs %>% purrr::map_int(~ .x$entry), tv_entries[!is.na(tv_entries)])
  aliases <- nlmixr_typical_value_aliases(model, exclude = removed)
  removed <- c(removed, attr(aliases, "entries"))
  covariate_refs <- refs %>% purrr::keep(~ length(.x$covariates) > 0)

  inline_aliases <- function(text) {
    for (tv in names(aliases)) {
      text <- text %>% replace_all(pattern = VariablePattern(tv), replacement = aliases[[tv]])
    }
    return(text)
  }
  # Unparsable code: MU_X is replaced by (MU_X + covariate terms)
  substitute_mu_as_text <- function(text, ref) {
    mu_expr <- substitute_nlmixr_mu_ref(as.name(ref$mu), ref$mu, ref$covariates)
    replacement <- paste0("(", deparse_nlmixr(mu_expr), ")")
    return(text %>% replace_all(pattern = VariablePattern(ref$mu), replacement = replacement))
  }
  rewrite <- function(text) {
    text <- inline_aliases(text)
    for (ref in covariate_refs) {
      if (!ref$mu %in% extract_nlmixr_tokens(text)) {
        next
      }
      expr <- tryCatch(str2lang(text), error = function(e) NULL)
      if (is.null(expr)) {
        text <- substitute_mu_as_text(text, ref)
      } else {
        text <- deparse_nlmixr(substitute_nlmixr_mu_ref(expr, ref$mu, ref$covariates))
      }
    }
    return(text)
  }
  rewrite_unknown <- function(text) {
    text <- inline_aliases(text)
    for (ref in covariate_refs) {
      text <- substitute_mu_as_text(text, ref)
    }
    return(text)
  }

  entry_records <- get_nlmixr_statement_entries(model) %>% purrr::map_int(~ .x$record)
  for (record_index in seq_along(model@model@list)) {
    record <- model@model@list[[record_index]]
    keep <- !which(entry_records == record_index) %in% removed
    statements <- record@statements@list[keep] %>%
      purrr::map(~ rewrite_nlmixr_statement(.x, fun = rewrite, fun_unknown = rewrite_unknown))
    if (!all(keep)) {
      statements <- remove_extra_line_breaks(statements)
    }
    record@statements@list <- statements
    model@model@list[[record_index]] <- record
  }
  model@compartments@properties@list <- model@compartments@properties@list %>%
    purrr::map(function(property) {
      property@rhs <- rewrite(property@rhs)
      return(property)
    })
  return(list(model = model, refs = refs))
}
