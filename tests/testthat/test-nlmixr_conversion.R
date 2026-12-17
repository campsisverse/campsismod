library(testthat)

context("Test the conversion to nlmixr2")

source(file.path(getwd(), test_path(), "test-utils.R"))

endpoints_model <- function() {
  return(CampsisModel(json = file.path(getwd(), test_path(), "json_examples", "1cpt_fo_endpoints_v2.json")))
}

endpoint_model <- function(error_model) {
  thetaAdd <- if (error_model == "proportional") NA else "ADD_RUV"
  thetaProp <- if (error_model == "additive") NA else "PROP_RUV"
  endpoint <- Endpoint("CONC", error_model, sigma = "RUV", theta_add = thetaAdd, theta_prop = thetaProp)
  return(endpoints_model() %>% replace(endpoint))
}

# Additive and proportional models leave one residual error THETA unused
export_endpoint_model <- function(error_model) {
  unused <- switch(error_model, additive = "THETA_PROP_RUV", proportional = "THETA_ADD_RUV", NA)
  expect_warning(
    nlmod <- endpoint_model(error_model) %>% export(dest = "nlmixr2"),
    regexp = if (is.na(unused)) NA else sprintf("Parameter\\(s\\) %s are not used", unused)
  )
  return(nlmod)
}

test_that("Export method works (endpoints, un-prefixed compartments)", {
  nlmod <- endpoints_model() %>% export(dest = "nlmixr2")
  expect_s4_class(nlmod, "nlmixr_model")

  omegaVar <- as.character(log(0.25^2 + 1))
  expect_equal(
    nlmod@ini,
    c(
      "THETA_BIO <- 1; label(\"Bioavailability\")",
      "THETA_KA <- 1; label(\"Absorption rate\")",
      "THETA_VC <- 10; label(\"Volume of central compartment\")",
      "THETA_CL <- 3; label(\"Clearance\")",
      "THETA_ADD_RUV <- 0.05; label(\"Additive residual error (SD)\")",
      "THETA_PROP_RUV <- 0.1; label(\"Proportional residual error (SD)\")",
      paste0("ETA_KA ~ ", omegaVar),
      paste0("ETA_VC ~ ", omegaVar),
      paste0("ETA_CL ~ ", omegaVar)
    )
  )

  expect_true(
    all(
      c(
        "d/dt(ABS)=-KA * ABS # Absorption depot",
        "d/dt(CENTRAL)=KA * ABS - (CL / VC) * CENTRAL # Central compartment",
        "CONC=CENTRAL / VC # Plasma concentration",
        "f(ABS)=BIO",
        "lag(ABS)=0.5",
        "CENTRAL(0)=0"
      ) %in%
        nlmod@model
    )
  )
  expect_false(any(grepl("\\bA_|EPS_|CONC_ERR", nlmod@model)))

  nlmixr_non_reg_test(nlmod, "1cpt_fo_endpoints")
  expect_type(parse(text = nlmod %>% to_string()), "expression")
})

test_that("Endpoints are mapped to the nlmixr2 residual error syntax", {
  expected <- c(
    additive = "CONC ~ add(THETA_ADD_RUV)",
    proportional = "CONC ~ prop(THETA_PROP_RUV)",
    combined1 = "CONC ~ add(THETA_ADD_RUV) + prop(THETA_PROP_RUV) + combined1()",
    combined2 = "CONC ~ add(THETA_ADD_RUV) + prop(THETA_PROP_RUV) + combined2()"
  )
  for (errorModel in names(expected)) {
    nlmod <- export_endpoint_model(errorModel)
    expect_equal(nlmod@model[length(nlmod@model)], expected[[errorModel]])
    expect_match(nlmod %>% to_string(), expected[[errorModel]], fixed = TRUE)
  }
})

test_that("Generated code is understood by rxode2/nlmixr2", {
  skip_if_not_installed("rxode2")
  expectedErrType <- c(additive = "add", proportional = "prop", combined1 = "add + prop", combined2 = "add + prop")
  for (errorModel in names(expectedErrType)) {
    nlmod <- export_endpoint_model(errorModel)
    ui <- suppressMessages(rxode2::rxode2(eval(parse(text = nlmod %>% to_string()))))
    expect_equal(as.character(ui$predDf$var), "CONC")
    expect_equal(as.character(ui$predDf$errType), expectedErrType[[errorModel]])
    if (errorModel %in% c("combined1", "combined2")) {
      expect_equal(as.character(ui$predDf$addProp), errorModel)
    }
    expect_equal(ui$theta[["THETA_CL"]], 3)
    expect_equal(ui$state, c("ABS", "CENTRAL"))
  }
})

test_that("OMEGA blocks, fixed parameters and legacy SIGMAs are exported", {
  model <- model_suite$testing$nonmem$advan4_trans4 %>%
    replace(Theta(name = "KA", index = 1, value = 1, fix = TRUE)) %>%
    replace(Omega(name = "CL", index = 2, index2 = 2, value = 0.025, fix = TRUE)) %>%
    replace(Omega(name = "V2", index = 3, index2 = 3, value = 0.025, fix = TRUE)) %>%
    add(Omega(name = "CL_V2", index = 3, index2 = 2, value = 0.01, type = "covar"))

  expect_warning(
    nlmod <- model %>% export(dest = "nlmixr2"),
    regexp = "SIGMA\\(s\\) EPS_PROP are not attached to any endpoint"
  )
  expect_equal(
    nlmod@ini,
    c(
      "THETA_KA <- fix(1)",
      "THETA_CL <- 5",
      "THETA_V2 <- 80",
      "THETA_V3 <- 20",
      "THETA_Q <- 4",
      "ETA_KA ~ 0.025",
      "ETA_CL + ETA_V2 ~ fix(c(0.025, 0.01, 0.025))",
      "ETA_V3 ~ 0.025",
      "ETA_Q ~ 0.025"
    )
  )
  # Compartment names are kept as is
  expect_true("d/dt(A_DEPOT)=-KA*A_DEPOT" %in% nlmod@model)
  expect_true("OBS_CP=CP*(0 + 1)" %in% nlmod@model)
})

test_that("THETA bounds are exported", {
  model <- endpoints_model() %>%
    replace(Theta(name = "KA", index = 2, value = 1, min = 0)) %>%
    replace(Theta(name = "VC", index = 3, value = 10, max = 100)) %>%
    replace(Theta(name = "CL", index = 4, value = 3, min = 0, max = 10, fix = TRUE)) %>%
    replace(Theta(name = "PROP_RUV", index = 6, value = 0.1, min = 0, max = 1))
  nlmod <- model %>% export(dest = "nlmixr2")
  expect_equal(
    nlmod@ini[2:6],
    c(
      "THETA_KA <- c(0, 1)",
      "THETA_VC <- c(-Inf, 10, 100)",
      "THETA_CL <- fix(c(0, 3, 10))",
      "THETA_ADD_RUV <- 0.05; label(\"Additive residual error (SD)\")",
      "THETA_PROP_RUV <- c(0, 0.1, 1)"
    )
  )

  skip_if_not_installed("rxode2")
  ui <- suppressMessages(rxode2::rxode2(eval(parse(text = nlmod %>% to_string()))))
  bounds <- ui$iniDf[!is.na(ui$iniDf$ntheta), c("name", "lower", "est", "upper", "fix")]
  bounds <- bounds[bounds$name %in% c("THETA_KA", "THETA_VC", "THETA_CL", "THETA_PROP_RUV"), ]
  expect_equal(bounds$lower, c(0, -Inf, 0, 0))
  expect_equal(bounds$upper, c(Inf, 100, 10, 1))
  expect_equal(bounds$fix, c(FALSE, FALSE, TRUE, FALSE))
})

test_that("Inconsistent THETA bounds give an explicit error", {
  model <- endpoints_model() %>% replace(Theta(name = "KA", index = 2, value = 1, min = 2))
  expect_error(model %>% export(dest = "nlmixr2"), regexp = "THETA 'THETA_KA': value \\(1\\) must be within its bounds \\[2, Inf\\]")
  model <- endpoints_model() %>% replace(Theta(name = "KA", index = 2, value = 1, min = 2, max = 1))
  expect_error(model %>% export(dest = "nlmixr2"), regexp = "min \\(2\\) must be lower than max \\(1\\)")
})

test_that("Unused parameters are not exported", {
  model <- endpoints_model() %>%
    add(Theta(name = "UNUSED", index = 7, value = 1)) %>%
    add(Omega(name = "UNUSED", index = 4, index2 = 4, value = 0.1))
  expect_warning(
    nlmod <- model %>% export(dest = "nlmixr2"),
    regexp = "Parameter\\(s\\) THETA_UNUSED, ETA_UNUSED are not used"
  )
  expect_false(any(grepl("UNUSED", nlmod@ini)))
})

test_that("Endpoint SIGMA with a non-unit variance raises a warning", {
  model <- endpoints_model() %>% replace(Sigma(name = "RUV", index = 1, index2 = 1, value = 0.5))
  expect_warning(model %>% export(dest = "nlmixr2"), regexp = "SIGMA 'EPS_RUV' has a variance of 0.5")
})

test_that("Unnamed compartments keep their prefixed name", {
  model <- model_suite$literature$filgrastim_pkpd_krzyzanski
  nlmod <- suppressWarnings(model %>% export(dest = "nlmixr2"))
  expect_true(any(grepl("d/dt(A_1)", nlmod@model, fixed = TRUE)))
})

mu_ref_model <- function() {
  return(CampsisModel(json = file.path(getwd(), test_path(), "json_examples", "1cpt_fo_mu_ref_v2.json")))
}

mu_ref_covariates_model <- function() {
  return(CampsisModel(json = file.path(getwd(), test_path(), "json_examples", "1cpt_fo_mu_ref_covariates_v2.json")))
}

test_that("Mu-referenced parameters follow the nlmixr2 conventions", {
  nlmod <- mu_ref_model() %>% export(dest = "nlmixr2")
  omegaVar <- as.character(log(0.25^2 + 1))
  expect_equal(
    nlmod@ini,
    c(
      "THETA_BIO <- 1; label(\"Bioavailability\")",
      "MU_KA <- log(1); label(\"Absorption rate\")",
      "MU_VC <- log(10); label(\"Volume of central compartment\")",
      "MU_CL <- log(3); label(\"Clearance\")",
      paste0("ETA_KA ~ ", omegaVar),
      paste0("ETA_VC ~ ", omegaVar),
      paste0("ETA_CL ~ ", omegaVar)
    )
  )
  # No TV/MU statements, no leftover blank lines, non mu-referenced BIO kept with its THETA
  expect_equal(
    nlmod@model,
    c(
      "BIO=THETA_BIO",
      "KA=exp(MU_KA + ETA_KA)",
      "VC=exp(MU_VC + ETA_VC)",
      "CL=exp(MU_CL + ETA_CL)",
      "d/dt(ABS)=-KA*ABS",
      "d/dt(CENTRAL)=KA*ABS - CL/VC*CENTRAL",
      "CONC=CENTRAL/VC",
      "f(ABS)=BIO"
    )
  )
  expect_type(parse(text = nlmod %>% to_string()), "expression")
})

test_that("Covariate terms on mu-references are moved into the model expressions", {
  nlmod <- mu_ref_covariates_model() %>% export(dest = "nlmixr2")
  expect_equal(
    nlmod@ini[1:8],
    c(
      "THETA_BIO <- 1; label(\"Bioavailability\")",
      "MU_KA <- log(1); label(\"Absorption rate\")",
      "MU_VC <- log(10); label(\"Volume of central compartment\")",
      "MU_CL <- log(3); label(\"Clearance\")",
      "THETA_VC_WT <- 1; label(\"Effect of weight on VC\")",
      "THETA_CL_WT <- 0.75; label(\"Effect of weight on CL\")",
      "THETA_CL_AGE <- 0.01; label(\"Effect of age on CL\")",
      "THETA_PROP_RUV <- 0.1; label(\"Proportional residual error (SD)\")"
    )
  )
  expect_equal(
    nlmod@model[1:4],
    c(
      "BIO=THETA_BIO",
      "KA=exp(MU_KA + ETA_KA)",
      "VC=exp(MU_VC + THETA_VC_WT * log(WT/70) + ETA_VC)",
      # Covariate terms follow MU_CL, whatever its position in the sum
      "CL=exp(ETA_CL + MU_CL + THETA_CL_WT * log(WT/70) - THETA_CL_AGE * (AGE - 40))"
    )
  )
  expect_false(any(grepl("^(TV|MU_)[A-Z]+=", nlmod@model)))
  expect_equal(nlmod@model[length(nlmod@model)], "CONC ~ prop(THETA_PROP_RUV)")
})

test_that("Mu-referencing is detected by rxode2/nlmixr2", {
  skip_if_not_installed("rxode2")
  nlmod <- mu_ref_covariates_model() %>% export(dest = "nlmixr2")
  ui <- suppressMessages(rxode2::rxode2(eval(parse(text = nlmod %>% to_string()))))
  muRef <- ui$muRefTable
  expect_equal(muRef$theta, c("MU_KA", "MU_VC", "MU_CL"))
  expect_equal(muRef$eta, c("ETA_KA", "ETA_VC", "ETA_CL"))
  expect_match(muRef$covariates[muRef$theta == "MU_CL"], "THETA_CL_WT", fixed = TRUE)
  expect_equal(ui$theta[["MU_CL"]], log(3))
  expect_equal(ui$theta[["THETA_BIO"]], 1)
})

test_that("Bounds of mu-referenced THETAs are log-transformed", {
  model <- mu_ref_model() %>%
    delete(Equation("TVKA")) %>%
    replace(Equation("MU_KA", "log(THETA_KA)")) %>% # THETA used directly
    replace(Theta(name = "KA", index = 2, value = 1, min = 0)) %>%
    replace(Theta(name = "VC", index = 3, value = 10, min = 1, max = 100)) %>%
    replace(Theta(name = "CL", index = 4, value = 3, max = 10, fix = TRUE))
  nlmod <- model %>% export(dest = "nlmixr2")
  expect_equal(
    nlmod@ini[2:4],
    c(
      "MU_KA <- log(1)", # min = 0 gives no constraint on the log scale
      "MU_VC <- c(log(1), log(10), log(100))",
      "MU_CL <- fix(c(-Inf, log(3), log(10)))"
    )
  )
  expect_true("KA=exp(MU_KA + ETA_KA)" %in% nlmod@model)
  expect_false(any(grepl("THETA_KA|MU_KA=", nlmod@model)))

  skip_if_not_installed("rxode2")
  ui <- suppressMessages(rxode2::rxode2(eval(parse(text = nlmod %>% to_string()))))
  bounds <- ui$iniDf[ui$iniDf$name %in% c("MU_VC", "MU_CL"), ]
  expect_equal(bounds$lower, c(log(1), -Inf))
  expect_equal(bounds$upper, c(log(100), log(10)))
  expect_equal(bounds$fix, c(FALSE, TRUE))
})

test_that("THETAs are not mu-referenced when the rewriting is not exact", {
  # THETA_KA also used elsewhere
  nlmod <- mu_ref_model() %>%
    add(Equation("KA_DOUBLE", "2*THETA_KA")) %>%
    export(dest = "nlmixr2")
  expect_equal(nlmod@ini[2:3], c("THETA_KA <- 1; label(\"Absorption rate\")", "MU_VC <- log(10); label(\"Volume of central compartment\")"))
  expect_equal(nlmod@model[1], "MU_KA=log(THETA_KA)")
  expect_true(all(c("KA=exp(MU_KA + ETA_KA)", "VC=exp(MU_VC + ETA_VC)") %in% nlmod@model))

  # Non-positive THETA value
  nlmod <- mu_ref_model() %>%
    replace(Theta(name = "KA", index = 2, value = -1)) %>%
    export(dest = "nlmixr2")
  expect_equal(nlmod@ini[2], "THETA_KA <- -1")
  expect_equal(nlmod@model[1], "MU_KA=log(THETA_KA)")

  # Models without mu-referencing are left untouched (typical values are kept)
  nlmod <- endpoints_model() %>% export(dest = "nlmixr2")
  expect_true(all(c("TVKA=THETA_KA", "KA=TVKA * exp(ETA_KA)") %in% nlmod@model))
})

test_that("Unsupported destination gives an explicit error", {
  expect_error(
    model_suite$pk$`1cpt_fo` %>% export(dest = "nlmixr"),
    regexp = "Only rxode2 \\(previously RxODE\\), mrgsolve and nlmixr2 are currently supported"
  )
})
