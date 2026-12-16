# Reference values for AdaptSim from rpact and gsDesign.
#
# Run from the repository root:
#   Rscript tests/r_reference/make_reference.R
# Writes tests/r_reference/reference.json (read by tests/test_r_parity.py).
#
# Every design is computed independently by rpact and, where gsDesign offers
# the same design, by gsDesign. Operating characteristics are evaluated on the
# canonical scale: `drift` is E[Z] at full information, so E[Z_k] =
# drift * sqrt(t_k).

suppressPackageStartupMessages({
  library(rpact)
  library(gsDesign)
  library(jsonlite)
})

DRIFTS <- c(0, 1, 2, 2.5, 3, 3.2415, 3.5, 4.2579)

num <- function(x) {
  if (is.null(x)) return(NULL)
  x <- suppressWarnings(as.numeric(x))
  x
}
mat <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.null(dim(x))) return(matrix(as.numeric(x), nrow = 1))
  unname(as.matrix(x))
}
field <- function(obj, name) tryCatch(obj[[name]], error = function(e) NULL)
safe <- function(expr) {
  warn <- character(0)
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(error = conditionMessage(e)), class = "refError")),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (inherits(val, "refError")) return(list(error = val$error))
  if (is.list(val) && length(warn) > 0) val$warnings <- unique(warn)
  val
}

# ---- spending-function maps -------------------------------------------------
AS <- list(
  list(id = "obf",        rpact = "asOF",  gamma = NA, sf = sfLDOF,     sfpar = 1),
  list(id = "pocock",     rpact = "asP",   gamma = NA, sf = sfLDPocock, sfpar = 1),
  list(id = "kd1",        rpact = "asKD",  gamma = 1,  sf = sfPower,    sfpar = 1),
  list(id = "kd2",        rpact = "asKD",  gamma = 2,  sf = sfPower,    sfpar = 2),
  list(id = "kd3",        rpact = "asKD",  gamma = 3,  sf = sfPower,    sfpar = 3),
  list(id = "hsd-4",      rpact = "asHSD", gamma = -4, sf = sfHSD,      sfpar = -4),
  list(id = "hsd1",       rpact = "asHSD", gamma = 1,  sf = sfHSD,      sfpar = 1)
)
BS <- list(
  list(id = "obf",    rpact = "bsOF",  gamma = NA, sf = sfLDOF,     sfpar = 1),
  list(id = "pocock", rpact = "bsP",   gamma = NA, sf = sfLDPocock, sfpar = 1),
  list(id = "kd1",    rpact = "bsKD",  gamma = 1,  sf = sfPower,    sfpar = 1),
  list(id = "kd2",    rpact = "bsKD",  gamma = 2,  sf = sfPower,    sfpar = 2),
  list(id = "hsd-2",  rpact = "bsHSD", gamma = -2, sf = sfHSD,      sfpar = -2)
)
TIMINGS <- list(
  c(1),
  c(0.5, 1),
  c(1, 2, 3) / 3,
  c(0.25, 0.5, 0.75, 1),
  c(0.2, 0.4, 0.6, 0.8, 1),
  c(0.3, 1),
  c(0.25, 0.6, 1),
  c(0.2, 0.5, 0.75, 1)
)

# ---- one design -------------------------------------------------------------
rpact_design <- function(sided, alpha, beta, timing, as, fut, bs) {
  K <- length(timing)
  args <- list(sided = sided, alpha = alpha, beta = beta, typeOfDesign = as$rpact)
  if (K > 1) args$informationRates <- timing else args$kMax <- 1L
  if (!is.na(as$gamma)) args$gammaA <- as$gamma
  if (fut != "none" && K > 1) {
    args$typeBetaSpending <- bs$rpact
    if (!is.na(bs$gamma)) args$gammaB <- bs$gamma
    args$bindingFutility <- (fut == "binding")
  }
  d <- do.call(getDesignGroupSequential, args)
  out <- list(
    criticalValues = num(d$criticalValues),
    futilityBounds = num(field(d, "futilityBounds")),
    alphaSpent = num(d$alphaSpent),
    betaSpent = num(field(d, "betaSpent")),
    stageLevels = num(d$stageLevels)
  )
  ch <- tryCatch(getDesignCharacteristics(d), error = function(e) NULL)
  if (!is.null(ch)) {
    out$characteristics <- list(
      nFixed = num(ch$nFixed), shift = num(ch$shift),
      inflationFactor = num(ch$inflationFactor),
      power = num(ch$power),
      rejectionProbabilities = num(field(ch, "rejectionProbabilities")),
      futilityProbabilities = num(field(ch, "futilityProbabilities")),
      asnH1 = num(field(ch, "averageSampleNumber1")),
      asnH01 = num(field(ch, "averageSampleNumber01")),
      asnH0 = num(field(ch, "averageSampleNumber0"))
    )
  }
  if (K > 1) {
    pw <- tryCatch(
      getPowerAndAverageSampleNumber(d, theta = DRIFTS / 10, nMax = 100),
      error = function(e) NULL
    )
    if (!is.null(pw)) {
      out$oc <- list(
        drift = DRIFTS,
        overallReject = num(pw$overallReject),
        rejectPerStage = mat(pw$rejectPerStage),
        futilityPerStage = mat(field(pw, "futilityPerStage")),
        overallFutility = num(field(pw, "overallFutility")),
        earlyStop = num(colSums(mat(pw$earlyStop), na.rm = TRUE)),
        asnFraction = num(pw$averageSampleNumber) / 100
      )
    }
  }
  list(design = d, out = out)
}

gs_design <- function(sided, alpha, beta, timing, as, fut, bs) {
  K <- length(timing)
  if (sided == 2 && fut != "none") return(list(error = "not offered by gsDesign"))
  if (K == 1) return(list(error = "k = 1 is a fixed design"))
  tt <- if (sided == 2) 2 else if (fut == "none") 1 else if (fut == "binding") 3 else 4
  args <- list(k = K, test.type = tt, alpha = alpha / sided, beta = beta,
               timing = timing, sfu = as$sf, sfupar = as$sfpar, n.fix = 1)
  if (fut != "none") {
    args$sfl <- bs$sf
    args$sflpar <- bs$sfpar
  }
  g <- do.call(gsDesign, args)
  lower <- if (tt == 1) rep(-20, K) else g$lower$bound
  p <- gsProbability(k = K, theta = DRIFTS, n.I = timing, a = lower, b = g$upper$bound)
  list(
    testType = tt,
    upper = num(g$upper$bound),
    lower = if (tt == 1) NULL else num(g$lower$bound),
    upperSpend = num(g$upper$spend),
    lowerSpend = if (tt %in% c(3, 4)) num(g$lower$spend) else NULL,
    maxInfoRatio = num(g$n.I[K]),
    shift = num((g$delta)^2 * g$n.I[K]),
    oc = list(
      drift = DRIFTS,
      upperProb = mat(p$upper$prob),
      lowerProb = mat(p$lower$prob),
      asnFraction = num(p$en)
    )
  )
}

designs <- list()
keep <- list()
add_design <- function(sided, alpha, beta, timing, as, fut, bs) {
  id <- paste0(
    "s", sided, "_a", alpha, "_b", beta, "_t", paste(round(timing, 4), collapse = "-"),
    "_", as$id, "_", fut, if (fut != "none") paste0("_", bs$id) else ""
  )
  r <- safe(rpact_design(sided, alpha, beta, timing, as, fut, bs))
  entry <- list(
    id = id, sided = sided, alpha = alpha, beta = beta, timing = timing,
    alphaSpending = as$id, futility = fut,
    betaSpending = if (fut != "none") bs$id else NULL
  )
  if (!is.null(r$error)) {
    entry$rpact <- list(error = r$error)
  } else {
    entry$rpact <- r$out
    if (!is.null(r$warnings)) entry$rpact$warnings <- r$warnings
    keep[[id]] <<- r$design
  }
  entry$gsDesign <- safe(gs_design(sided, alpha, beta, timing, as, fut, bs))
  designs[[length(designs) + 1]] <<- entry
  invisible(id)
}

for (sided in c(1, 2)) {
  alpha <- if (sided == 1) 0.025 else 0.05
  for (timing in TIMINGS) {
    for (as in AS) {
      for (beta in c(0.2, 0.1)) add_design(sided, alpha, beta, timing, as, "none", NULL)
      if (length(timing) == 1) next
      for (fut in c("nonbinding", "binding")) {
        for (bs in BS) add_design(sided, alpha, 0.2, timing, as, fut, bs)
        for (bs in BS[c(1, 3)]) add_design(sided, alpha, 0.1, timing, as, fut, bs)
      }
    }
  }
  cat("sided", sided, "done:", length(designs), "designs\n")
}
# One-sided alpha 0.05 and two-sided alpha 0.01 spot checks.
for (as in AS[c(1, 2, 5)]) {
  add_design(1, 0.05, 0.2, c(1, 2, 3) / 3, as, "none", NULL)
  add_design(1, 0.05, 0.2, c(1, 2, 3) / 3, as, "nonbinding", BS[[3]])
  add_design(2, 0.01, 0.1, c(1, 2, 3) / 3, as, "none", NULL)
}

# ---- endpoint-level checks ---------------------------------------------------
get_design <- function(sided, alpha, beta, timing, as_id, fut, bs_id = NULL) {
  as <- AS[[which(vapply(AS, function(a) a$id, "") == as_id)]]
  bs <- if (is.null(bs_id)) NULL else BS[[which(vapply(BS, function(b) b$id, "") == bs_id)]]
  rpact_design(sided, alpha, beta, timing, as, fut, bs)$design
}
EXAMPLES <- list(
  dapa    = list(sided = 1, alpha = 0.025, beta = 0.2, timing = c(0.5, 1), as = "obf", fut = "nonbinding", bs = "kd1"),
  emperor = list(sided = 1, alpha = 0.025, beta = 0.1, timing = c(0.5, 1), as = "kd3", fut = "none", bs = NULL),
  sprint  = list(sided = 2, alpha = 0.05, beta = 0.1, timing = c(0.25, 0.5, 0.75, 1), as = "kd2", fut = "binding", bs = "kd1"),
  hsd3    = list(sided = 1, alpha = 0.025, beta = 0.1, timing = c(1, 2, 3) / 3, as = "hsd-4", fut = "nonbinding", bs = "hsd-2"),
  poc3two = list(sided = 2, alpha = 0.05, beta = 0.2, timing = c(1, 2, 3) / 3, as = "pocock", fut = "none", bs = NULL),
  fixed   = list(sided = 1, alpha = 0.025, beta = 0.2, timing = c(1), as = "obf", fut = "none", bs = NULL)
)

power_fields <- function(p, nName) {
  list(
    overallReject = num(p$overallReject),
    rejectPerStage = num(field(p, "rejectPerStage")),
    futilityPerStage = num(field(p, "futilityPerStage")),
    futilityStop = num(field(p, "futilityStop")),
    earlyStop = num(field(p, "earlyStop")),
    expected = num(field(p, nName))
  )
}

endpoint <- list()
for (ex in names(EXAMPLES)) {
  e <- EXAMPLES[[ex]]
  d <- get_design(e$sided, e$alpha, e$beta, e$timing, e$as, e$fut, e$bs)
  for (ratio in c(1, 2)) {
    # Survival: HR below 1 is benefit, so directionUpper = FALSE.
    for (hr in c(0.65, 0.74, 0.75, 0.8, 0.9)) {
      for (events in c(800, 400)) {
        res <- safe({
          p <- getPowerSurvival(d, hazardRatio = hr, maxNumberOfEvents = events,
                                maxNumberOfSubjects = events * 10, directionUpper = FALSE,
                                allocationRatioPlanned = ratio)
          power_fields(p, "expectedNumberOfEvents")
        })
        endpoint[[length(endpoint) + 1]] <- list(
          example = ex, type = "tte", effect = hr, maxN = events, ratio = ratio,
          call = "getPowerSurvival", rpact = res
        )
      }
      res <- safe({
        s <- getSampleSizeSurvival(d, hazardRatio = hr, allocationRatioPlanned = ratio)
        list(maxNumberOfEvents = num(field(s, "maxNumberOfEvents")),
             eventsFixed = num(field(s, "eventsFixed")))
      })
      gsfix <- safe(list(nFixed = num(nEvents(hr = hr, alpha = e$alpha / e$sided, beta = e$beta, ratio = ratio, sided = 1))))
      endpoint[[length(endpoint) + 1]] <- list(
        example = ex, type = "tte", effect = hr, ratio = ratio,
        call = "getSampleSizeSurvival", rpact = res, gsDesign = gsfix
      )
    }
    # Continuous: MD above 0 is benefit; normal approximation (known variance).
    for (md in c(0.15, 0.25, 0.3, 0.4)) {
      for (sd in c(1, 2)) {
        for (n in c(500, 1000)) {
          res <- safe({
            p <- getPowerMeans(d, alternative = md, stDev = sd, maxNumberOfSubjects = n,
                               normalApproximation = TRUE, allocationRatioPlanned = ratio)
            power_fields(p, "expectedNumberOfSubjects")
          })
          endpoint[[length(endpoint) + 1]] <- list(
            example = ex, type = "continuous", effect = md, sd = sd, maxN = n, ratio = ratio,
            call = "getPowerMeans", rpact = res
          )
        }
        res <- safe({
          s <- getSampleSizeMeans(d, alternative = md, stDev = sd, normalApproximation = TRUE,
                                  allocationRatioPlanned = ratio)
          list(maxNumberOfSubjects = num(field(s, "maxNumberOfSubjects")),
               nFixed = num(field(s, "nFixed")))
        })
        gsfix <- safe(list(nFixed = num(nNormal(delta1 = md, sd = sd, alpha = e$alpha / e$sided, beta = e$beta, ratio = ratio, sided = 1))))
        endpoint[[length(endpoint) + 1]] <- list(
          example = ex, type = "continuous", effect = md, sd = sd, ratio = ratio,
          call = "getSampleSizeMeans", rpact = res, gsDesign = gsfix
        )
      }
    }
    # Binary: OR below 1 is benefit; pi1 = treatment, pi2 = control.
    for (p0 in c(0.2, 0.4)) {
      for (or in c(0.65, 0.75, 0.8, 0.9)) {
        p1 <- p0 * or / (1 - p0 + p0 * or)
        for (n in c(2000, 4000)) {
          res <- safe({
            p <- getPowerRates(d, pi1 = p1, pi2 = p0, maxNumberOfSubjects = n,
                               directionUpper = FALSE, allocationRatioPlanned = ratio)
            power_fields(p, "expectedNumberOfSubjects")
          })
          endpoint[[length(endpoint) + 1]] <- list(
            example = ex, type = "binary", effect = or, controlRate = p0, pi1 = p1, maxN = n, ratio = ratio,
            call = "getPowerRates", rpact = res
          )
        }
        res <- safe({
          s <- getSampleSizeRates(d, pi1 = p1, pi2 = p0, allocationRatioPlanned = ratio)
          list(maxNumberOfSubjects = num(field(s, "maxNumberOfSubjects")),
               nFixed = num(field(s, "nFixed")))
        })
        # nBinomial: ratio = n2 / n1, so with p1 the treatment rate this is the
        # fixed sample size for treatment : control = 1 / ratio (the test allows for it)
        gsfix <- safe(list(nFixed = num(nBinomial(p1 = p1, p2 = p0, alpha = e$alpha / e$sided, beta = e$beta, ratio = ratio, sided = 1))))
        endpoint[[length(endpoint) + 1]] <- list(
          example = ex, type = "binary", effect = or, controlRate = p0, pi1 = p1, ratio = ratio,
          call = "getSampleSizeRates", rpact = res, gsDesign = gsfix
        )
      }
    }
  }
}

# ---- normal distribution spot values (for the app's own pnorm/qnorm) -------
zs <- c(-8, -6, -5, -4, -3, -2.5, -2, -1.5, -1, -0.5, 0, 0.3, 1, 1.96, 2.5, 3, 4, 5, 6)
ps <- c(1e-12, 1e-9, 1e-7, 1e-5, 1e-4, 0.001, 0.0125, 0.025, 0.05, 0.1, 0.2, 0.5, 0.8, 0.975, 0.999, 1 - 1e-6)

out <- list(
  generated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  versions = list(
    R = R.version.string,
    rpact = as.character(packageVersion("rpact")),
    gsDesign = as.character(packageVersion("gsDesign"))
  ),
  drifts = DRIFTS,
  normal = list(z = zs, pnorm = pnorm(zs), p = ps, qnorm = qnorm(ps)),
  designs = designs,
  endpoint = endpoint
)

# Written gzipped: tests/test_r_parity.py reads reference.json.gz
path <- file.path("tests", "r_reference", "reference.json.gz")
con <- gzfile(path, "wb")
writeLines(toJSON(out, auto_unbox = TRUE, digits = 12, na = "null", null = "null"), con)
close(con)
cat("wrote", path, "with", length(designs), "designs and", length(endpoint), "endpoint checks\n")
nerr <- sum(vapply(designs, function(d) !is.null(d$rpact$error), TRUE))
cat("rpact errors:", nerr, "\n")
if (nerr > 0) {
  msgs <- unique(vapply(designs[vapply(designs, function(d) !is.null(d$rpact$error), TRUE)], function(d) d$rpact$error, ""))
  cat(head(msgs, 10), sep = "\n")
}
