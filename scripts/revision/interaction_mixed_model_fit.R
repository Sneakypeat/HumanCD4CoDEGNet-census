#!/usr/bin/env Rscript
# B9, stage 2 of 2: per-edge negative-binomial mixed model of the perturbation-by-activation
# interaction (R3 major 1). Stage 1 (interaction_mixed_model_extract.py) built the pseudobulks:
# one unit per guide x donor x lane for the regulator's guides, and one pooled non-targeting
# unit per donor x lane.
#
# Model, fitted separately for every tested edge (regulator r, target t), on r's guide units:
#
#   y ~ NB2(mu, phi)                                    variance mu + mu^2 / phi
#   log mu = log(lib)                                   summed total UMI of the unit
#          + log(rate of t in the non-targeting cells of the SAME donor and lane)
#          + (b0 + g0[guide] + d0[donor])               perturbation effect at rest
#          + (bS + gS[guide] + dS[donor]) * S           perturbation-by-activation interaction
#   log phi = c0 + c1 * log(n_cells)                    a sum of n cells is less overdispersed
#
#   S = 1 at 48 h. g* (guide) and d* (donor) are independent normal random effects.
#   Donor, lane (batch) and state enter through the donor-lane control rate. Each donor-lane
#   cell holds 1,600 to 3,300 control cells against a few cells per guide unit, so that rate is
#   used as known. Every lane holds one activation state only, so the state main effect is not
#   separable from lane; it is carried by the control rate and is not the tested quantity. bS is,
#   and it is identified because perturbed and control cells share every donor-lane cell.
#
#   A first version fitted the control units jointly, with one fixed baseline per donor-lane
#   cell. On the synthetic controls the near-exact fit of the large control units pushed the
#   single NB dispersion to its Poisson boundary although guide units were 1.5-fold
#   overdispersed, and the optimiser failed on most edges; hence the control-rate offset.
#
# A usable fit needs a converged optimiser, a positive-definite Hessian and a finite covariance
# for the fixed effects. A random-effect variance estimated on its boundary (zero) breaks that
# (singular Hessian, or "singular convergence" with NaN standard errors). Such a
# term is dropped and the model refitted: the refit is the same maximum-likelihood fit (that
# variance is zero either way), so it is recorded as the full model with that term at zero, not
# as a reduced model. Likewise an NB2 overdispersion running off to infinity is the Poisson
# boundary, and the model is refitted as Poisson (recorded in `family`). An edge whose fit still
# fails is reported as not estimable.
#
# Wald z for bS gives p; BH across all tested edges. A small-sample check uses t with 3 df
# (four donors). Effects are converted to log2 for comparison with the census.
#
# Usage: Rscript interaction_mixed_model_fit.R <in_dir> <out_prefix> <cores> [max_edges]

suppressPackageStartupMessages({
  library(data.table); library(glmmTMB); library(parallel); library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
in_dir <- args[1]; out_prefix <- args[2]; cores <- as.integer(args[3])
max_edges <- if (length(args) >= 4) as.integer(args[4]) else NA_integer_
set.seed(20261124)

read_parts <- function(kind) {
  f <- sort(Sys.glob(file.path(in_dir, sprintf("interaction_mm.*.%s.csv.gz", kind))))
  stopifnot(length(f) >= 1)
  rbindlist(lapply(f, fread))
}
U <- read_parts("units")
C <- read_parts("counts")
ef <- sort(Sys.glob(file.path(in_dir, "interaction_mm*.edges.csv")))
stopifnot(length(ef) >= 1)
T <- fread(ef[1])
for (f in ef[-1]) stopifnot(isTRUE(all.equal(T, fread(f))))   # every shard used the same edges
stopifnot(!anyDuplicated(U$unit_id), all(C$unit_id %in% U$unit_id), all(C$count > 0))
if (!is.na(max_edges)) T <- T[seq_len(min(max_edges, nrow(T)))]

U[, dl := paste(donor, lane, sep = "|")]
U[, S := as.integer(state == "Stim48hr")]
stopifnot(U[, uniqueN(state), by = lane]$V1 == 1)          # a lane never spans two states
ntc <- U[regulator == "NTC"]
stopifnot(!anyDuplicated(ntc$dl))                          # one control unit per donor-lane
# control counts per (donor-lane, target), all tested targets
NC <- C[unit_id %in% ntc$unit_id][ntc, on = "unit_id", .(dl = i.dl, target_ensg, count)]
setkey(NC, target_ensg)
setkey(C, target_ensg)
by_reg <- split(U[regulator != "NTC"], by = "regulator")
stopifnot(all(unlist(lapply(by_reg, function(R) all(R$dl %in% ntc$dl)))))

RE <- c(g0 = "(1 | guide)", gS = "(0 + S | guide)", d0 = "(1 | donor)", dS = "(0 + S | donor)")
fe <- "y ~ 1 + S + offset(off)"
CTRL <- glmmTMBControl(optCtrl = list(iter.max = 2000, eval.max = 2000))

fit_terms <- function(D, terms, fam) {
  f <- as.formula(paste(c(fe, RE[terms]), collapse = " + "))
  suppressWarnings(tryCatch(
    if (fam == "nbinom2") {
      glmmTMB(f, family = nbinom2, dispformula = ~ log(n_cells), data = D, control = CTRL)
    } else {
      glmmTMB(f, family = poisson, data = D, control = CTRL)
    },
    error = function(e) NULL))
}

# log phi at the median unit; phi running off to infinity is the Poisson boundary
log_phi <- function(m, D) {
  d <- fixef(m)$disp                        # slope is dropped when n_cells does not vary
  slope <- if (length(d) > 1 && is.finite(d[2])) d[2] else 0
  unname(d[1] + slope * log(median(D$n_cells)))
}

# a usable fit: optimiser converged, Hessian positive definite, finite fixed-effect covariance
good <- function(m) {
  !is.null(m) && isTRUE(m$sdr$pdHess) && m$fit$convergence == 0 &&
    all(is.finite(diag(vcov(m)$cond))) && all(diag(vcov(m)$cond) > 0)
}

re_sd <- function(m) {
  v <- VarCorr(m)$cond
  out <- c(g0 = NA, gS = NA, d0 = NA, dS = NA)
  # glmmTMB names repeated grouping factors guide, guide.1, ...; map by the term's variable
  for (nm in names(v)) {
    var <- if (rownames(v[[nm]])[1] == "S") "S" else "0"
    grp <- sub("\\.[0-9]+$", "", nm)
    out[paste0(if (grp == "guide") "g" else "d", var)] <- attr(v[[nm]], "stddev")[1]
  }
  out
}

fit_edge <- function(i) {
  e <- T[i]
  D <- copy(by_reg[[e$regulator]])
  if (is.null(D)) return(data.table(i = i, status = "no_cells"))
  D[, y := 0]
  D[C[.(e$target_ensg), nomatch = 0L], on = "unit_id", y := as.numeric(i.count)]
  rate <- ntc[, .(dl, lib_ntc = lib, y_ntc = 0)]
  rate[NC[.(e$target_ensg), nomatch = 0L], on = "dl", y_ntc := as.numeric(i.count)]
  n_zero_ctrl <- sum(rate$y_ntc == 0)
  rate[, r := (y_ntc + 0.5) / lib_ntc]
  D[rate, on = "dl", off := log(lib) + log(i.r)]
  D[, `:=`(guide = factor(guide), donor = factor(donor))]
  terms <- names(RE)
  dropped <- character(0)
  fam <- "nbinom2"
  m <- fit_terms(D, terms, fam)
  for (k in 1:6) {                         # move parameters found on a boundary onto it
    if (is.null(m) || good(m)) break
    changed <- FALSE
    sd <- re_sd(m)
    zero <- names(sd)[!is.na(sd) & sd < 1e-3 & names(sd) %in% terms]
    if (length(zero) > 0) {
      terms <- setdiff(terms, zero); dropped <- c(dropped, zero); changed <- TRUE
    }
    if (fam == "nbinom2" && log_phi(m, D) > log(1e4)) {
      fam <- "poisson"; changed <- TRUE
    }
    if (!changed) break
    m <- fit_terms(D, terms, fam)
  }
  base <- data.table(i = i, n_units = nrow(D), n_cells = sum(D$n_cells),
                     n_guides = uniqueN(D$guide), n_donors = uniqueN(D$donor),
                     n_rest_units = sum(D$S == 0), n_stim_units = sum(D$S == 1),
                     y_total = sum(D$y), ctrl_dl_zero = n_zero_ctrl,
                     at_zero = paste(dropped, collapse = ";"), family = fam)
  if (!good(m)) return(cbind(base, status = "not_estimable"))
  b <- fixef(m)$cond; V <- vcov(m)$cond
  sd <- re_sd(m)
  se0 <- sqrt(V[1, 1]); seS <- sqrt(V["S", "S"])
  st <- b[1] + b["S"]
  se_st <- sqrt(V[1, 1] + V["S", "S"] + 2 * V[1, "S"])
  l2 <- 1 / log(2)
  cbind(base, status = "ok",
        rest = unname(b[1]) * l2, rest_se = se0 * l2,
        stim = unname(st) * l2, stim_se = se_st * l2,
        inter = unname(b["S"]) * l2, inter_se = seS * l2,
        z_inter = unname(b["S"]) / seS,
        sd_guide_rest = sd["g0"] * l2, sd_guide_inter = sd["gS"] * l2,
        sd_donor_rest = sd["d0"] * l2, sd_donor_inter = sd["dS"] * l2,
        log_phi = if (fam == "nbinom2") log_phi(m, D) else Inf,
        disp_slope = if (fam == "nbinom2" && length(fixef(m)$disp) > 1)
          unname(fixef(m)$disp[2]) else NA_real_)
}

t0 <- Sys.time()
res <- mclapply(seq_len(nrow(T)), fit_edge, mc.cores = cores, mc.preschedule = FALSE)
bad <- which(vapply(res, function(x) inherits(x, "try-error") || !is.data.frame(x), TRUE))
if (length(bad) > 0)                       # a code error, not a statistical failure: stop loudly
  stop(sprintf("%d edge fits raised errors; first (edge %d): %s", length(bad), bad[1],
               as.character(res[[bad[1]]])))
res <- rbindlist(res, fill = TRUE)
stopifnot(nrow(res) == nrow(T), !anyDuplicated(res$i))
setorder(res, i)
out <- cbind(T[, .(regulator, target, target_ensg, kind, match_id, lfc_Rest, se_Rest,
                   lfc_Stim48, se_Stim48)], res[, !"i"])
out[, p_inter := 2 * pnorm(-abs(z_inter))]
out[, p_inter_t3 := 2 * pt(-abs(z_inter), df = 3)]
ok <- out$status == "ok"
out[ok, q_inter := p.adjust(p_inter, "BH")]
out[ok, q_inter_t3 := p.adjust(p_inter_t3, "BH")]
out[, census_diff := lfc_Stim48 - lfc_Rest]
out[, right_sign := sign(inter) == sign(census_diff)]
con <- gzfile(paste0(out_prefix, "_edges.csv.gz"), "w")   # local data.table lacks zlib
write.csv(out, con, row.names = FALSE); close(con)

zc <- qnorm(0.975)
summ <- function(d) {
  o <- d[status == "ok"]
  sc <- function(x, y) if (nrow(o) > 2 && sd(x) > 0 && sd(y) > 0) cor(x, y, method = "spearman") else NA
  list(n_tested = nrow(d), n_estimable = nrow(o),
       n_all_four_variances_free = sum(o$at_zero == ""),
       n_poisson_boundary = sum(o$family == "poisson"),
       q05_right_sign = sum(o$q_inter < 0.05 & o$right_sign),
       q05_right_sign_frac_of_tested = sum(o$q_inter < 0.05 & o$right_sign) / nrow(d),
       q05_wrong_sign = sum(o$q_inter < 0.05 & !o$right_sign),
       q05_t3_right_sign = sum(o$q_inter_t3 < 0.05 & o$right_sign),
       model_opposite_signs = sum(sign(o$rest) != sign(o$stim)),
       model_opposite_and_both_endpoints_p05 = sum(sign(o$rest) != sign(o$stim) &
         abs(o$rest / o$rest_se) > zc & abs(o$stim / o$stim_se) > zc),
       spearman_rest_vs_census = sc(o$rest, o$lfc_Rest),
       spearman_stim_vs_census = sc(o$stim, o$lfc_Stim48),
       spearman_inter_vs_census_diff = sc(o$inter, o$census_diff))
}
S <- list(`_what` = "per-edge NB mixed model of the perturbation-by-activation interaction",
          model = paste("guide units of the regulator; y ~ 1 + S + offset(log(lib) + log(control",
                        "rate, same donor and lane)) + (1|guide) + (0+S|guide) + (1|donor) +",
                        "(0+S|donor); nbinom2, dispformula ~ log(n_cells)"),
          batch_structure = paste("every lane carries one activation state; lane crossed with",
                                  "donor within state; state main effect not separable from lane"),
          glmmTMB_version = as.character(packageVersion("glmmTMB")),
          minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
          reversals = summ(out[kind == "rev"]), stable_matched = summ(out[kind == "stable"]),
          variance_at_zero_counts = as.list(table(unlist(strsplit(out$at_zero[out$at_zero != ""], ";")))),
          family_counts = as.list(table(out$family)),
          status_counts = as.list(table(out$status)))
write_json(S, paste0(out_prefix, ".json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(toJSON(S, auto_unbox = TRUE, pretty = TRUE, digits = 4), "\n")
