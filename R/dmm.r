# =============================================================================*
# Level 3: Dirichlet-multinomial mixture (DMM) for mosaic types
#
# The code is based on the model described in Holmes, Harris & Quince 2012, PLoS ONE.
# DOI: 10.1371/journal.pone.0030126
# Alpha update: Newton step on the precision, then the Minka (2000) fixed point.
# Section F says when the fixed point is guaranteed not to decrease the likelihood.
# Base R only (stats for kmeans, rgamma, rmultinom).
#
# References
#   Holmes I, Harris K, Quince C (2012) Dirichlet multinomial mixtures: generative
#     models for microbial metagenomics. PLoS ONE 7: e30126.
#   Minka TP (2000, revised 2012) Estimating a Dirichlet distribution. Technical
#     report. Equation numbers below refer to the 2012 revision.
#   Dempster AP, Laird NM, Rubin DB (1977) Maximum likelihood from incomplete data
#     via the EM algorithm. JRSS B 39: 1-38 (generalized EM).
#   Pauli F, Racugno W, Ventura L (2011) Bayesian composite marginal likelihoods.
#     Statistica Sinica 21: 149-164 (tau * loglik in BIC/ICL).
#
#
# A. Where this file is called from
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Package code: only get_mosaic_types() in R/mosaic.R calls into this file.
#   check_k_order() (mosaic.R) reaches it through get_mosaic_types().
#   print() dispatches print.pulse_dmm() on get_mosaic_types(...)$clusters.
#   .mosaic_cvis_dmm() (mosaic.R) reads fit$U, $loglik, $BIC, $ICL, $limit.
#
# B. The main functions in this script
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Entry points (called from get_mosaic_types())
#   .resolve_n_scale()      dmm_control$n_scale     -> one number
#   .resolve_temperature()  dmm_control$temperature -> tau in (0, 1]
#   .sig_to_counts()        signatures x totals x n_scale -> pseudo-counts X
#   .fit_dmm()              fit one K, composition only     -> pulse_dmm
#   .fit_dmm2()             fit one K, composition + configuration -> pulse_dmm
#   .calibrate_dmm_tau()    choose tau by simulated ECE (temperature = "calibrate")
#   .temper_dmm()           same alpha and pi, new tau
#   .score_dmm(), .score_dmm2()  memberships for rows left out of the fit
# Engine
#   .dmm_triplets()      sparse (i, j, x) form of X, row totals, log J_i!/prod X_ij!
#   .dmm_logdens()       N x K matrix of log P(X_i | alpha_k)       [Holmes p. 4]
#   .dmm_em()            EM loop: E-step [Eq. 12], pi [Eq. 13], alpha [Eq. 11]
#   .dmm_update_alpha()  M-step for one alpha_k: Newton on A, then Minka Eq. 55
#   .dmm_grad_A()        gradient and Hessian of the M-step objective in A
#   .fit_mm()            multinomial mixture (the A -> Inf limit), initialization
#   .new_pulse_dmm(), .new_pulse_dmm2()  tempered U, BIC, ICL, object
# Helpers
#   .gsum() block sums | .lse_rows() log-sum-exp | .dmm_simulate() draw from a fit
#   .gauss_logdens(), .gauss_mstep()  Gaussian channel of .fit_dmm2()
#
#
# C. Workflow
# ~~~~~~~~~~~
#  1. get_mosaic_types() resolves n_scale and tau, then .sig_to_counts() turns
#     each signature row back into pseudo-counts (signature x row total).
#  2. For every candidate K it calls .fit_dmm() (or .fit_dmm2()). Each start:
#     k-means on the Hellinger embedding -> multinomial mixture (.fit_mm) ->
#     test for the multinomial limit -> DMM EM (.dmm_em). Best loglik is kept.
#  3. .new_pulse_dmm() applies tau AFTER fitting: memberships, BIC and ICL are
#     tempered; alpha, pi and loglik are not.
#  4. get_mosaic_types() picks K by ICL (default) from the validity table.
#  5. Optional: "calibrate" refits B simulated maps (.calibrate_dmm_tau) and
#     re-tempers the chosen fit (.temper_dmm). If the data were subsampled,
#     .score_dmm() assigns the remaining rows.
#
# Call tree (who calls what). [mosaic.R] / [utils.R] = defined elsewhere.
#
# get_mosaic_types()                                         [mosaic.R]
#  |-- .resolve_n_scale()
#  |-- .resolve_temperature()
#  |-- .sig_to_counts()                                       -> X
#  |-- for K in n_mosaic_types:
#  |    |-- configuration = NULL:  .fit_dmm(X, K, tau)
#  |    |    |-- .local_seed()                                [utils.R]
#  |    |    |-- .dmm_triplets() ............................ .gsum()
#  |    |    |-- for each start:
#  |    |    |    |-- stats::kmeans()   (Hellinger embedding)
#  |    |    |    |-- .fit_mm() ................................ .lse_rows()
#  |    |    |    |-- .dmm_grad_A()     (multinomial-limit test)
#  |    |    |    |-- limit:     .dmm_logdens(), .lse_rows()
#  |    |    |    `-- no limit:  .dmm_update_alpha()  (warm-up M-step)
#  |    |    |                   .dmm_em()
#  |    |    |                    |-- .dmm_logdens() ........ .gsum()
#  |    |    |                    |-- .lse_rows()
#  |    |    |                    `-- .dmm_update_alpha()
#  |    |    |                         |-- .dmm_grad_A()
#  |    |    |                         `-- .gsum()
#  |    |    `-- .new_pulse_dmm(best) ...... .dmm_logdens(), .lse_rows()
#  |    |-- configuration given:  .fit_dmm2(X, Y, K, tau, w)
#  |    |    |-- .local_seed(), .dmm_triplets(), stats::kmeans(), .gauss_mstep()
#  |    |    |-- EM loop: .dmm_logdens(), .gauss_logdens(), .lse_rows(),
#  |    |    |            .dmm_update_alpha(), .gauss_mstep()
#  |    |    `-- .new_pulse_dmm2(best) ..... .dmm_logdens(), .gauss_logdens()
#  |    `-- .mosaic_cvis_dmm(fit)                              [mosaic.R]
#  |-- temperature = "calibrate":
#  |    |-- .calibrate_dmm_tau(final)
#  |    |    |-- .local_seed()                                 [utils.R]
#  |    |    `-- for b in 1:B: .dmm_simulate(), .dmm_triplets(), .dmm_em(),
#  |    |                      .dmm_logdens(), .lse_rows(), .gsum()
#  |    `-- .temper_dmm(final) ........... .dmm_triplets(), .new_pulse_dmm()
#  `-- N > sample_size:
#       |-- .sig_to_counts()   (all rows)
#       `-- .score_dmm() or .score_dmm2() ... .dmm_triplets(), .dmm_logdens(),
#                                             (.gauss_logdens()), .lse_rows()
#
#
# D. Holmes et al. (2012) equations used here
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Throughout the script we refer back to Holmes et al (2012) by their equation
# numbers, tagged [Holmes Eq. n] in the comments.
#
# Notation  Holmes            this file
#           S taxa            C class pairs (columns of X)
#           X_ij reads        x_ij pseudo-counts, fractional (Section E4)
#           J_i               n_i = rowSums(X)  (tr$n)
#           theta (precision) A = sum(alpha_k)  (fit$concentration)
#           m (mean)          m = alpha_k / A
#           E[z_ik]           R[i, k] in EM; U[i, k] after tempering
#
# Eq.  1     multinomial likelihood; log J_i!/prod X_ij! is tr$lcoef.
#            .fit_mm() is a mixture of Eq. 1 terms.
# Eq.  2     Dirichlet with alpha = theta * m.
# Eq.  3-4   mixture prior with weights pi_k.
# p. 4       P(X_i | alpha_k) = B(alpha_k + X_i) / B(alpha_k) * J_i!/prod X_ij!,
#            B(a) = prod Gamma(a_j) / Gamma(sum a_j). Computed by .dmm_logdens().
# Eq.  9     evidence P(X | Q) = prod_i sum_k pi_k P(X_i | alpha_k):
#            sum(.lse_rows(logdens + log pi)) = fit$loglik.
# Eq. 10     log posterior with Gamma hyperprior. NOT used (Section E1).
# Eq. 11     expected complete-data objective. .dmm_update_alpha() maximizes it
#            for one k with weights r = E[z_ik], hyperprior terms dropped.
# Eq. 12     E[z_ik]: R in .dmm_em(); tempered version in .new_pulse_dmm().
# Eq. 13     pi_k = mean_i E[z_ik]: colMeans(R).
# Eq. 14-15  Laplace approximation to the evidence for choosing K. NOT used;
#            BIC and ICL instead (Section E3).
#
#
# E. Where this file departs from Holmes et al. (2012)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# E1 No Gamma hyperprior on alpha (Eq. 5-6): maximum likelihood, not their
#    maximum posterior estimate. The hyperprior keeps alpha away from 0 and
#    infinity; here alpha_min and A_max do that as hard bounds.
# E2 M-step: Holmes minimize -Eq. 11 in lambda = log alpha with BFGS (GSL).
#    Here: Newton on log A, then the Minka fixed point. Section F.
# E3 Choice of K: Holmes use the Laplace evidence (Eq. 14) and note that AIC
#    and BIC "can give misleading results". Here BIC and ICL with tau * loglik,
#    because overlapping neighborhoods make loglik a composite likelihood
#    that counts each edge about 1/tau times (tau = "auto").
# E4 Counts: Holmes have integer reads. Here x_ij are kernel- and
#    membership-weighted pseudo-counts, often below 1. lgamma() accepts them,
#    but the DM "density" is then a weighted pseudo-likelihood, not a pmf.
# E5 Holmes do not describe initialization. Here: k-means -> multinomial
#    mixture -> DMM, and the multinomial mixture is returned unchanged when
#    no component shows overdispersion (limit = "multinomial").
# E6 Not in Holmes: the temperature tau and the configuration channel.
#
#
# F. The alpha update: Minka (2000), and why it replaces BFGS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Holmes do not use or cite Minka. Their M-step is BFGS on Eq. 11 (p. 5).
#
# Objective for component k (Eq. 11 without hyperprior), weights r_i = E[z_ik]:
#   l(a) = sum_i r_i [ lgamma(A) - lgamma(n_i + A)
#                      + sum_j ( lgamma(x_ij + a_j) - lgamma(a_j) ) ],  A = sum_j a_j
# Minka fixed point (Polya distribution, Eq. 55, Appendix B), weighted:
#   a_j <- a_j * sum_i r_i [psi(x_ij + a_j) - psi(a_j)]
#              / sum_i r_i [psi(n_i + A)  - psi(A)]
# It maximizes a lower bound on l that touches l at the current a, so it is a
# minorize-maximize step. Non-negative weights r_i keep the bound term by term.
#
# When it is guaranteed not to decrease l:
#   - the bound on Gamma(A) / Gamma(n_i + A) holds for any n_i > 0;
#   - the bound on Gamma(x + a) / Gamma(a) (Minka bound 127) needs x >= 1,
#     and Minka notes that it reverses below 1. Zero cells drop out exactly.
#   So the guarantee holds when every non-zero x_ij >= 1. With pseudo-counts
#   below 1 (E4), and after the alpha_min floor or the A_max cap, it is not
#   guaranteed. Step (i), the Newton step, has no line search and no guarantee.
#
# Why the fixed point instead of BFGS:
#   1. Closed form: no line search, no tuning, no GSL. One step costs
#      O(non-zero cells), because psi(0 + a) - psi(a) = 0 removes zero cells
#      and the class-pair signatures are sparse (.dmm_triplets()).
#   2. Positivity is automatic: a multiplicative update keeps a_j > 0, so the
#      log reparameterization Holmes need for BFGS is unnecessary.
#   3. EM only needs an M-step that raises Eq. 11, not one that maximizes it
#      (generalized EM; Dempster et al. 1977). Two inner steps per EM iteration
#      are enough; running BFGS to convergence inside every M-step is wasted
#      work while R is still changing.
#   4. Its known weakness is slow movement of the precision A when the optimum
#      is large or infinite (little overdispersion, which large pseudo-count
#      totals make common). Minka (Section 4.2) calls the precision fixed point
#      "very slow" and gives second-order updates (Eq. 84-91). Step (i) is that
#      idea: a safeguarded Newton step in log A with the mean held fixed.
# =============================================================================*


# -----------------------------------------------------------------------------*
# 1. Input preparation ----
# -----------------------------------------------------------------------------*


#' Convert signatures back to weighted pair counts
#'
#' @param signatures Output of \code{compute_all_signatures()}, rows summing to 1.
#' @param totals Per-row totals; defaults to \code{attr(signatures, "totals")}.
#' @param n_scale Multiplier on the totals, for sensitivity analysis (for
#'   example 0.5 and 2).
#' @return Numeric matrix of non-negative, possibly fractional counts, NA rows dropped.
#' @keywords internal
#' @noRd
.sig_to_counts <- function(signatures, totals = attr(signatures, "totals"), n_scale = 1) {
        if (is.null(totals))
                stop("No totals: add `attr(signatures, \"totals\") <- rs` in compute_all_signatures().",
                     call. = FALSE)
        ok <- stats::complete.cases(signatures)
        X <- unclass(signatures)[ok, , drop = FALSE] * (totals[ok] * n_scale)
        attr(X, "valid") <- which(ok)
        X
}
# n_scale = "auto": 1 / mean neighborhoods per edge, so the summed
# pseudo-counts equal the number of distinct contributing edges.
.resolve_n_scale <- function(n_scale, signatures) {
        if (identical(n_scale, "auto")) {
                m <- attr(signatures, "edge_multiplicity")
                if (is.null(m) || !is.finite(m) || m <= 0)
                        stop("n_scale = \"auto\" needs attr(signatures, \"edge_multiplicity\"). ",
                             "Recompute with compute_all_signatures(), or pass a number.", call. = FALSE)
                return(1 / m)
        }
        if (!is.numeric(n_scale) || length(n_scale) != 1L || !is.finite(n_scale) || n_scale <= 0)
                stop("`dmm_control$n_scale` must be \"auto\" or one positive number.", call. = FALSE)
        n_scale
}
# Temperature tau on the per-unit evidence, r_ik ∝ pi_k * DM(x_i | alpha_k)^tau.
# "auto" and "calibrate" both start at 1 / mean neighborhoods per edge; "calibrate"
# later replaces it by .calibrate_dmm_tau() for the selected k.
.resolve_temperature <- function(temperature, signatures) {
        if (identical(temperature, "auto") || identical(temperature, "calibrate")) {
                m <- attr(signatures, "edge_multiplicity")
                if (is.null(m) || !is.finite(m) || m <= 0)
                        stop("temperature = \"", temperature, "\" needs attr(signatures, ",
                             "\"edge_multiplicity\"). Recompute with compute_all_signatures(), ",
                             "or pass a number.", call. = FALSE)
                return(min(1, 1 / m))
        }
        if (!is.numeric(temperature) || length(temperature) != 1L || !is.finite(temperature) ||
            temperature <= 0 || temperature > 1)
                stop("`dmm_control$temperature` must be \"auto\", \"calibrate\" or one number in (0, 1].",
                     call. = FALSE)
        temperature
}
# -----------------------------------------------------------------------------*
# 2. DMM engine ----
# -----------------------------------------------------------------------------*

# Grouped sums over contiguous blocks: one cumsum, about 5x faster than rowsum().
# `ends` = cumsum(tabulate(group)); empty groups return 0.
.gsum <- function(v, ends) {
        cs <- c(0, cumsum(v))
        cs[ends + 1L] - cs[c(0L, ends[-length(ends)]) + 1L]
}

# Non-zero triplet form of the pair counts X: zero cells contribute nothing to either step.
# which() returns column-major order, so column blocks are contiguous; `orow` gives row blocks.
.dmm_triplets <- function(X) {
        nz <- which(X > 0, arr.ind = TRUE)
        tr <- list(i = nz[, 1], j = nz[, 2], x = X[nz], n = rowSums(X),
                   N = nrow(X), C = ncol(X))
        tr$orow  <- order(tr$i, method = "radix")
        tr$rends <- cumsum(tabulate(tr$i, tr$N))
        tr$cends <- cumsum(tabulate(tr$j, tr$C))
        tr$lcoef <- lgamma(tr$n + 1) - .gsum(lgamma(tr$x + 1)[tr$orow], tr$rends)  # log J_i!/prod X_ij! [Holmes Eq. 1]
        tr
}

# N x K matrix of log DM(x_i | alpha_k), multinomial coefficient included.
# log B(alpha_k + X_i) - log B(alpha_k) + lcoef [Holmes p. 4]; zero cells add 0.
.dmm_logdens <- function(tr, alpha) {
        K <- nrow(alpha)
        out <- matrix(0, tr$N, K)
        for (k in seq_len(K)) {
                a <- alpha[k, ]
                A <- sum(a)
                v <- lgamma(tr$x + a[tr$j]) - lgamma(a[tr$j])
                out[, k] <- lgamma(A) - lgamma(tr$n + A) + .gsum(v[tr$orow], tr$rends) + tr$lcoef
        }
        out
}

# Row-wise log-sum-exp via max.col (no apply()). Subtracting the row maximum
# keeps exp() from underflowing: DM log densities of large counts are in the
# thousands. Called by .fit_mm(), .dmm_em(), .new_pulse_dmm(), .fit_dmm(),
# .calibrate_dmm_tau(), .score_dmm(), .fit_dmm2() and .score_dmm2().
.lse_rows <- function(L) {
        m <- L[cbind(seq_len(nrow(L)), max.col(L, ties.method = "first"))]
        m + log(rowSums(exp(L - m)))
}

# Dirichlet precision gradient (and Hessian) of the weighted DM log-likelihood in A = sum(alpha),
# mean m fixed. Zero cells contribute nothing, so only the non-zero triplets are summed.
# In words: if every alpha_kj is scaled by the same factor (mean profile fixed),
# does the fit get better or worse, and how fast?
# Returns the first derivative of the type-k log-likelihood with respect to the precision A (and, if hess = TRUE, the second derivative).
.dmm_grad_A <- function(tr, r, m, A, hess = FALSE, r_min = 1e-8) {
       
        # Non-zero cells whose unit belongs to type k with weight > r_min.
        # Units with r ~ 0 add ~0; skipping them saves time.
        keep <- which(r[tr$i] > r_min)
        # Per kept cell: unit weight r_i, count x_ij, mean share m_j, alpha_j = A m_j
        rk <- r[tr$i[keep]]
        xk <- tr$x[keep]
        mj <- m[tr$j[keep]]
        amj <- A * mj # alpha_j = theta * m_j with A = theta [Holmes Eq. 2]
        # Per unit (same r_min filter): total n_i and weight r_i
        rows <- r > r_min
        nr <- tr$n[rows]
        rr <- r[rows]
        # g = dl/dA: unit term (always < 0) + cell term (always > 0)
        g <- sum(rr * (digamma(A) - digamma(nr + A))) +
                sum(rk * mj * (digamma(xk + amj) - digamma(amj)))
        if (!hess) return(g)
        h <- sum(rr * (trigamma(A) - trigamma(nr + A))) +
                sum(rk * mj^2 * (trigamma(xk + amj) - trigamma(amj)))
        c(g, h)
}

# M-step for one component, weights r = E[z_ik]: raises Holmes Eq. 11 without the
# hyperprior terms (Holmes use BFGS here; see header, Section F). Each inner step does
#  (i) a safeguarded Newton search for the precision A in log A, mean fixed. Newton
#      is used only where the likelihood is concave in log A; elsewhere it takes a
#      unit step uphill. Far above the optimum the likelihood is convex in log A,
#      and plain Newton then runs to infinity.
# (ii) one Minka (2000) fixed-point step on the full vector, which never decreases
#      the likelihood.
# Step (i) handles the slow part of the fixed point: on its own it moves A only a
# little per iteration, so a large or infinite optimum would take hundreds of EM
# iterations to approach. A is capped at A_max (the multinomial limit).
.dmm_update_alpha <- function(tr, r, a, inner = 2L, newton = 5L, alpha_min = 1e-4,
                              A_max = 1e6, r_min = 1e-8) {
        keep <- which(r[tr$i] > r_min)
        rk   <- r[tr$i[keep]]; xk <- tr$x[keep]; jk <- tr$j[keep]
        rows <- r > r_min; nr <- tr$n[rows]; rr <- r[rows]
        w <- numeric(length(tr$x))
        for (s in seq_len(inner)) {
                m <- a / sum(a)
                for (t in seq_len(newton)) {
                        A  <- sum(a)
                        gh <- .dmm_grad_A(tr, r, m, A, hess = TRUE, r_min = r_min)
                        d1 <- A * gh[1]; d2 <- d1 + A^2 * gh[2]       # derivatives in log A
                        step <- if (is.finite(d2) && d2 < 0) -d1 / d2 else sign(d1)
                        # At most a factor e^2 per step, so one bad Hessian
                        # cannot throw A orders of magnitude away.
                        step <- max(min(step, 2), -2)
                        A_new <- min(A * exp(step), A_max)
                        a <- pmax(A_new * m, alpha_min)
                        if (abs(step) < 1e-4 || A_new >= A_max) break
                }
                A   <- sum(a)
                w[keep] <- rk * (digamma(xk + a[jk]) - digamma(a[jk]))
                num <- .gsum(w, tr$cends)
                den <- sum(rr * (digamma(nr + A) - digamma(A)))
                a   <- pmax(a * num / den, alpha_min)          # Minka Eq. 55, weighted by r
                if (sum(a) > A_max) a <- pmax(a * (A_max / sum(a)), alpha_min)
        }
        a
}

# Multinomial mixture EM (a mixture of Holmes Eq. 1 terms): the DMM in the limit
# A -> Inf. Used to initialize the DMM, and as the exact solution when the
# data show no overdispersion. It is cheap (closed-form M-step) and gives
# the DMM a start whose mean profiles are already the right ones.
# Internals: .lse_rows()
# Called from: .fit_dmm()
.fit_mm <- function(X, lab, K, max_iter = 200L, tol = 1e-7) {
        
        # Number of units
        N <- nrow(X)
        # responsibility matrix R[i,k] is the probability that unit i belongs to 
        # type k.
        R <- matrix(0, N, K)
        # We start out with a single one in each row. Assigned to the k-means 
        # types.
        R[cbind(seq_len(N), lab)] <- 1
        # Previous log-likelihood. -Inf, so the convergence test cannot
        # pass on the first iteration.
        ll_old <- -Inf
        # EM over max_iter iterations. 
        for (it in seq_len(max_iter)) {
                
                # M-step
                # Type profile matrix: KxC; C is the number of class pairs.
                # Row k holds the class-pair probabilities of mosaic type k.
                # + 1e-10 so a class pair absent from a type gets a tiny, not a
                # zero, probability: log(0) would exclude every unit with that
                # pair from the type for good.
                Th   <- crossprod(R, X) + 1e-10
                Th <- Th / rowSums(Th)
                # mixing weight: share of units in k
                pi_k <- pmax(colMeans(R), .Machine$double.eps)
                
                # E-step
                # X %*% t(log(Th)): data term; rep(log(pi_k), each = N): prior term.
                L    <- X %*% t(log(Th)) + rep(log(pi_k), each = N)
                # unit log-likelihood     
                lse  <- .lse_rows(L)
                # update responsibilities; Bayes Rule in logs. 
                R <- exp(L - lse)
                # total log-likelihood
                ll <- sum(lse)
                # Stop when the relative change in log-likelihood < tol (1e-7),
                # or after max_iter passes (not reported: this is only a start)
                if (abs(ll - ll_old) < tol * abs(ll)) break
                ll_old <- ll
                
        }
        list(R = R, theta = Th)
}

# DMM EM from given parameters. Always untempered: tempering the E-step is
# deterministic annealing, and below a critical tau all components merge into one
# (planted 4-zone fixture: ARI 0.93 at tau = 0.5, 0 at tau = 0.13).
.dmm_em <- function(tr, alpha, pi_k, max_iter = 500L, tol = 1e-5,
                    alpha_min = 1e-4, A_max = 1e6) {
        eps <- .Machine$double.eps
        trace <- numeric(0); converged <- FALSE
        for (it in seq_len(max_iter)) {
                L   <- .dmm_logdens(tr, alpha) + rep(log(pi_k), each = tr$N)
                lse <- .lse_rows(L)
                R   <- exp(L - lse)                            # E[z_ik] [Holmes Eq. 12]
                trace[it] <- sum(lse)                          # log evidence [Holmes Eq. 9]
                if (it > 1L && abs(trace[it] - trace[it - 1L]) < tol * abs(trace[it])) {
                        converged <- TRUE; break
                }
                pi_k <- pmax(colMeans(R), eps)                 # [Holmes Eq. 13]
                for (k in seq_len(nrow(alpha)))
                        alpha[k, ] <- .dmm_update_alpha(tr, R[, k], alpha[k, ],
                                                        alpha_min = alpha_min, A_max = A_max)
        }
        list(R = R, alpha = alpha, pi = pi_k, loglik = trace[length(trace)],
             trace = trace, converged = converged)
}

# Assemble a pulse_dmm object from untempered EM output (alpha, pi, loglik, trace,
# converged, limit). Temperature tau acts after fitting, as a power on each unit's
# evidence: U_ik ∝ pi_k DM(x_i | alpha_k)^tau. The criteria get the composite-
# likelihood magnitude adjustment (Pauli, Racugno & Ventura 2011). BIC and ICL replace
# the Laplace evidence of Holmes Eq. 14-15 (header, Section E3). BIC uses
# tau * loglik, and ICL adds the entropy of the tempered U. loglik stays untempered.
.new_pulse_dmm <- function(fit, tr, K, tau, colnames_X = NULL, valid = NULL) {
        df  <- if (fit$limit == "multinomial") K * (tr$C - 1L) + (K - 1L) else K * tr$C + (K - 1L)
        BIC <- -2 * tau * fit$loglik + df * log(tr$N)
        L   <- tau * .dmm_logdens(tr, fit$alpha) + rep(log(fit$pi), each = tr$N)
        R   <- exp(L - .lse_rows(L))
        EN  <- -sum(R[R > 0] * log(R[R > 0]))
        colnames(fit$alpha) <- colnames_X
        structure(list(U = R, cluster = max.col(R, ties.method = "first"),
                       alpha = fit$alpha, pi = fit$pi, K = K, tau = tau,
                       loglik = fit$loglik, BIC = BIC, ICL = BIC + 2 * EN, df = df,
                       concentration = rowSums(fit$alpha), limit = fit$limit,
                       trace = fit$trace, converged = fit$converged, valid = valid),
                  class = "pulse_dmm")
}

#' Fit a Dirichlet-multinomial mixture
#'
#' Each start: k-means on the Hellinger embedding, then a multinomial mixture
#' (cheap), then DMM EM from there. If the precision gradient is still positive
#' at \code{A_max} for every component under the multinomial fit, the data show
#' no overdispersion: the multinomial mixture is the DMM solution and EM is
#' skipped (\code{limit = "multinomial"}).
#'
#' @param X Count matrix (N x C), from \code{.sig_to_counts()}. Fractional counts are fine.
#' @param K Number of mosaic types.
#' @param n_start Random restarts; best log-likelihood kept.
#' @param max_iter,tol EM limits; \code{tol} is on the relative log-likelihood change.
#' @param A_init Starting precision sum(alpha) for the DMM EM.
#' @param alpha_min Floor on alpha. A pair absent from a type would otherwise get
#'   alpha -> 0, which forbids any unit containing that pair from joining it.
#' @param A_max Cap on the precision. At the cap the DMM equals a multinomial
#'   mixture to numerical precision for any realistic count total.
#' @param tau Temperature on the per-unit evidence, in \[0, 1\], applied after
#'   fitting: alpha and pi are the untempered estimates, memberships are
#'   U_ik ∝ pi_k DM(x_i | alpha_k)^tau (tau -> 0 sends them to \code{pi}), and
#'   BIC uses tau * loglik. 1 is the plain DMM.
#' @param seed Optional integer seed.
#' @return Object of class \code{pulse_dmm}: memberships \code{U} (N x K), hard
#'   \code{cluster}, \code{alpha} (K x C), mixing weights \code{pi}, \code{loglik},
#'   \code{BIC}, \code{ICL} (both lower is better; magnitude-adjusted by tau),
#'   \code{tau}, \code{limit}, \code{trace}, \code{converged}.
#' @keywords internal
#' @noRd
.fit_dmm <- function(X, K, n_start = 5L, max_iter = 500L, tol = 1e-5,
                     A_init = 50, alpha_min = 1e-4, A_max = 1e6, tau = 1, seed = NULL) {
        
        
        # Checks first, so bad input fails before any fitting.
        X <- as.matrix(X)
        if (any(X < 0, na.rm = TRUE) || anyNA(X)) stop("`X` must be non-negative with no NA.", call. = FALSE)
        if (any(rowSums(X) <= 0)) stop("Every row of `X` needs a positive total.", call. = FALSE)
        if (K < 1L || K > nrow(X)) stop("`K` must be between 1 and nrow(X).", call. = FALSE)
        if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0 || tau > 1)
                stop("`tau` must be one number in [0, 1].", call. = FALSE)
        n_u <- nrow(unique(sqrt(X / rowSums(X))))
        if (K > n_u) stop("`K` (", K, ") exceeds the ", n_u,
                          " distinct row compositions of `X`.", call. = FALSE)
        .local_seed(seed)
        
        # Sparse triplet form of the pair counts.
        tr  <- .dmm_triplets(X)
        # Hellinger embedding for the k-means start: Euclidean distance on it is
        # the Hellinger distance between compositions, so k-means groups rows
        # by composition and not by their total count.
        H   <- sqrt(X / tr$n)
        eps <- .Machine$double.eps
        best <- NULL
        
        for (st in seq_len(n_start)) {
                
                lab <- if (K == 1L) {
                        rep(1L, tr$N) 
                } else {
                        stats::kmeans(H, 
                                      centers = K,
                                      nstart = 1L,
                                      iter.max = 50L,
                                      algorithm = "MacQueen")$cluster
                }
                
                # Fit mixture model on untransformed contact counts (X not H, H 
                # only in kmeans). 
                mm   <- .fit_mm(X, lab, K)
                # Responsibilities from Multinomial mixture model 
                R    <- mm$R
                # Mixture weights 
                pi_k <- pmax(colMeans(R), eps)
                
                # Multinomial-limit test. As A -> Inf the DM converges to the
                # multinomial, because the Dirichlet collapses to its mean. A
                # positive gradient at A_max means the likelihood still rises
                # with precision: no overdispersion in that component. If this
                # holds for all K types, the multinomial mixture is the solution
                # and DMM EM is skipped.
                limit <- all(
                        vapply(seq_len(K), function(k)
                                .dmm_grad_A(
                                        tr, 
                                        R[, k], 
                                        mm$theta[k, ],
                                        A_max) > 0, logical(1)
                               )
                        )
                
                if (limit) {
                        alpha <- pmax(mm$theta * A_max, alpha_min)
                        L <- .dmm_logdens(tr, alpha) + rep(log(pi_k), each = tr$N)
                        lse <- .lse_rows(L)
                        fit <- list(
                                R         = exp(L - lse), 
                                alpha     = alpha, 
                                pi        = pi_k, 
                                loglik    = sum(lse),
                                trace     = sum(lse), 
                                converged = TRUE
                                )
                } else {
                        # Keep each type's mean profile. 
                        alpha <- pmax(mm$theta * A_init, alpha_min)
                        # One M-step per type before EM, so the precision starts
                        # near its optimum for the multinomial responsibilities
                        # instead of at the arbitrary A_init.
                        for (k in seq_len(K))
                                alpha[k, ] <- .dmm_update_alpha(
                                        tr, 
                                        R[, k],
                                        alpha[k, ],
                                        alpha_min = alpha_min, 
                                        A_max = A_max
                                        )
                        # Here we fit the DMM model. 
                        fit <- .dmm_em(tr, alpha, pi_k, max_iter = max_iter, tol = tol,
                                       alpha_min = alpha_min, A_max = A_max)
                }
                fit$start <- st
                fit$limit <- if (limit) "multinomial" else "dirichlet-multinomial"
                if (is.null(best) || fit$loglik > best$loglik) best <- fit
        }
        .new_pulse_dmm(best, tr, K, tau, colnames(X), attr(X, "valid"))
}

# -----------------------------------------------------------------------------*
# 3. Tempering, calibration and scoring ----
# -----------------------------------------------------------------------------*

# Same fit, new temperature: recomputes U, cluster, BIC and ICL; alpha and pi unchanged.
.temper_dmm <- function(fit, X, tau) {
        tr <- .dmm_triplets(as.matrix(X))
        .new_pulse_dmm(list(alpha = unname(fit$alpha), pi = fit$pi, loglik = fit$loglik,
                            trace = fit$trace, converged = fit$converged, limit = fit$limit),
                       tr, fit$K, tau, colnames(fit$alpha), fit$valid)
}

# Simulate counts from a fitted DMM with given row totals `n`. Fractional totals:
# draw round(n) (at least 1) multinomial counts, then rescale each row to n.
.dmm_simulate <- function(alpha, pi_k, n) {
        N <- length(n); C <- ncol(alpha)
        z <- sample.int(nrow(alpha), N, replace = TRUE, prob = pi_k)
        G <- matrix(stats::rgamma(N * C, shape = alpha[z, , drop = FALSE]), N, C)
        empty <- rowSums(G) <= 0                       # all shapes tiny: fall back to the mode
        if (any(empty)) G[cbind(which(empty), max.col(alpha[z[empty], , drop = FALSE]))] <- 1
        size <- pmax(1L, round(n))
        X <- t(vapply(seq_len(N), function(i) as.numeric(stats::rmultinom(1L, size[i], G[i, ])),
                      numeric(C)))
        list(X = X * (n / size), z = z)
}

#' Temperature by parametric-bootstrap ECE
#'
#' Simulates \code{B} count matrices from \code{fit} with the observed row
#' totals, refits each by (untempered) EM started at the generating
#' parameters, so labels stay aligned with the simulated truth without
#' matching. Expected calibration error (ECE) is the mean gap between the
#' top-class membership and the share of units actually in that class,
#' over \code{n_bins} confidence bins. Each refit is rescored at every grid temperature and the
#' top-class reliability bins are pooled over the \code{B} maps.
#'
#' The simulator is the fitted DMM itself: rows are independent and the model
#' is correct by construction. The search corrects sharpness from estimating
#' alpha and pi. It cannot see misspecification or dependence between rows.
#' @param fit A \code{pulse_dmm} object.
#' @param n Row totals of the fitted count matrix.
#' @param tau_grid Candidate temperatures in (0, 1].
#' @param B Simulated maps.
#' @return List with the selected \code{tau} and a \code{table} (tau, ece,
#'   mean confidence, accuracy) over the grid.
#' @keywords internal
#' @noRd
.calibrate_dmm_tau <- function(fit, n, tau_grid = exp(seq(log(0.01), 0, length.out = 25L)),
                               B = 50L, n_bins = 10L, max_iter = 200L, tol = 1e-5,
                               alpha_min = 1e-4, A_max = 1e6, seed = NULL) {
        .local_seed(seed)
        G <- length(tau_grid)
        s_conf <- s_acc <- n_bin <- matrix(0, G, n_bins)
        alpha <- unname(fit$alpha)
        for (b in seq_len(B)) {
                sim <- .dmm_simulate(alpha, fit$pi, n)
                tr  <- .dmm_triplets(sim$X)
                em  <- .dmm_em(tr, alpha, fit$pi, max_iter = max_iter, tol = tol,
                               alpha_min = alpha_min, A_max = A_max)
                ld  <- .dmm_logdens(tr, em$alpha)
                lp  <- rep(log(em$pi), each = tr$N)
                for (g in seq_len(G)) {
                        L    <- tau_grid[g] * ld + lp
                        R    <- exp(L - .lse_rows(L))
                        top  <- max.col(R, ties.method = "first")
                        conf <- R[cbind(seq_len(tr$N), top)]
                        bin  <- pmin(n_bins, 1L + floor(conf * n_bins))
                        s_conf[g, ] <- s_conf[g, ] + .gsum(conf[order(bin)], cumsum(tabulate(bin, n_bins)))
                        s_acc[g, ]  <- s_acc[g, ] + tabulate(bin[top == sim$z], n_bins)
                        n_bin[g, ]  <- n_bin[g, ] + tabulate(bin, n_bins)
                }
        }
        tot <- rowSums(n_bin)
        tab <- data.frame(tau = tau_grid, ece = rowSums(abs(s_acc - s_conf)) / tot,
                          mean_conf = rowSums(s_conf) / tot, accuracy = rowSums(s_acc) / tot)
        list(tau = tab$tau[which.min(tab$ece)], table = tab, B = B)
}

#' Memberships and log predictive density for new rows (held-out blocks, unsampled units)
#' @param fit A \code{pulse_dmm} object.
#' @param X_new Count matrix with the same columns as the fitted \code{X}.
#' @param tau Temperature; defaults to the one the model was fitted at.
#' @return List with \code{U}, \code{cluster}, per-row \code{logpred} and its sum \code{loglik}.
#' @keywords internal
#' @noRd
.score_dmm <- function(fit, X_new, tau = if (is.null(fit$tau)) 1 else fit$tau) {
        X_new <- as.matrix(X_new)
        if (ncol(X_new) != ncol(fit$alpha)) stop("Column mismatch with the fitted model.", call. = FALSE)
        tr  <- .dmm_triplets(X_new)
        ld  <- .dmm_logdens(tr, fit$alpha)
        lp  <- rep(log(fit$pi), each = tr$N)
        # Predictive density: always untempered, so it stays a proper density
        # for held-out comparisons; only memberships use tau.
        lse <- .lse_rows(ld + lp)
        L   <- tau * ld + lp
        U   <- exp(L - .lse_rows(L))
        list(U = U, cluster = max.col(U, ties.method = "first"),
             logpred = lse, loglik = sum(lse))
}

#' @rdname get_mosaic_types
#' @return \code{print.pulse_dmm} returns \code{x} invisibly.
#' @export
print.pulse_dmm <- function(x, ...) {
        cat(sprintf("Dirichlet-multinomial mixture: K = %d, N = %d, C = %d\n",
                    x$K, nrow(x$U), ncol(x$alpha)))
        cat(sprintf("logLik %.1f | BIC %.1f | ICL %.1f (lower is better) | %s after %d iterations\n",
                    x$loglik, x$BIC, x$ICL,
                    if (x$converged) "converged" else "NOT converged", length(x$trace)))
        if (identical(x$limit, "multinomial"))
                cat("Multinomial limit: no overdispersion detected; concentrations sit at the cap.\n")
        if (!is.null(x$tau) && x$tau != 1)
                cat(sprintf("Temperature:   %.3g (memberships, BIC and ICL; logLik untempered)\n", x$tau))
        cat("Sizes:        ", tabulate(x$cluster, x$K), "\n")
        cat("Concentration:", signif(x$concentration, 3), "\n")
        invisible(x)
}


# -----------------------------------------------------------------------------*
# 4. Two-channel mixture (composition x configuration) ----
# -----------------------------------------------------------------------------*

# Two-channel mixture: DMM on signature counts (composition) x diagonal
# Gaussian on configuration features (arrangement). One label per unit, shared
# by both channels. Tempered composite evidence (memberships, BIC, ICL):
#   tau * log DM(x_i | alpha_k) + w * log N(y_i | mu_k, diag(s2_k)) + log pi_k
# tau is the DMM temperature (edge overcounting); w weights the arrangement
# channel against the tempered composition evidence. As in .dmm_em(), EM runs
# untempered: it maximizes log DM + (w / tau) log N, the same channel balance at
# temperature 1. Tempering inside EM is deterministic annealing and merges all
# components once the configuration channel carries no zone signal.
# A diagonal Gaussian is used for the configuration features because they
# are few, roughly continuous kappa values, and a full covariance per type
# would add many parameters for little gain.

# N x K matrix of log N(y_i | mu_k, diag(s2_k)).
.gauss_logdens <- function(Y, mu, s2) {
        K <- nrow(mu); out <- matrix(0, nrow(Y), K)
        for (k in seq_len(K)) {
                Z <- sweep(Y, 2, mu[k, ])^2
                out[, k] <- -0.5 * (rowSums(sweep(Z, 2, s2[k, ], "/")) +
                                            sum(log(2 * pi * s2[k, ])))
        }
        out
}

# Weighted means and variances per component; s2_min floors the variances.
.gauss_mstep <- function(Y, R, s2_min) {
        nk <- pmax(colSums(R), .Machine$double.eps)
        mu <- crossprod(R, Y) / nk
        s2 <- matrix(0, ncol(R), ncol(Y))
        for (k in seq_len(ncol(R))) {
                Z <- sweep(Y, 2, mu[k, ])^2
                s2[k, ] <- colSums(R[, k] * Z) / nk[k]
        }
        list(mu = mu, s2 = sweep(s2, 2, s2_min, pmax))
}

#' Fit the two-channel (composition x configuration) mixture
#'
#' @param X Count matrix (N x C) from \code{.sig_to_counts()}.
#' @param Y Configuration features (N x L), no NA.
#' @param K Number of mosaic types.
#' @param tau DMM temperature, in (0, 1].
#' @param w Weight of the configuration channel, > 0.
#' @param n_start Starts. The first three start from k-means on both channels,
#'   on configuration only and on composition only; the rest on both.
#' @return A \code{pulse_dmm} object with extra \code{mu}, \code{s2}, \code{w},
#'   \code{channels = "composition+configuration"}. \code{loglik} is the
#'   untempered composite log-likelihood log DM + (w / tau) log N; BIC uses
#'   tau * loglik, as for the one-channel DMM.
#' @keywords internal
#' @noRd
.fit_dmm2 <- function(X, Y, K, tau = 1, w = 1, n_start = 5L, max_iter = 500L, tol = 1e-5,
                      A_init = 50, alpha_min = 1e-4, A_max = 1e6, seed = NULL) {
        X <- as.matrix(X); Y <- as.matrix(Y)
        if (nrow(X) != nrow(Y)) stop("`X` and `Y` need the same rows.", call. = FALSE)
        if (anyNA(Y) || anyNA(X)) stop("`X` and `Y` must have no NA.", call. = FALSE)
        if (any(rowSums(X) <= 0)) stop("Every row of `X` needs a positive total.", call. = FALSE)
        if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau > 1)
                stop("`tau` must be one number in (0, 1].", call. = FALSE)
        if (!is.numeric(w) || length(w) != 1L || !is.finite(w) || w <= 0)
                stop("The configuration weight must be one positive number.", call. = FALSE)
        .local_seed(seed)
        
        tr <- .dmm_triplets(X)
        N  <- tr$N; eps <- .Machine$double.eps
        # Variance floor: a type whose units share one kappa value would
        # otherwise get variance 0 and an infinite density.
        s2_min <- pmax(1e-3 * apply(Y, 2, stats::var), 1e-8)
        
        # Initialization embeddings, each block scaled to total variance 1, so
        # neither channel dominates k-means by having more columns. Different
        # starts use different channels, because a zone may be visible in
        # only one of them.
        H  <- sqrt(X / tr$n)
        Hs <- H / sqrt(max(sum(apply(H, 2, stats::var)), eps))
        Ys <- scale(Y)
        Ys[!is.finite(Ys)] <- 0
        Ys <- Ys / sqrt(ncol(Y))
        emb <- list(both = cbind(Hs, Ys), conf = Ys, comp = Hs)
        n_dist <- function(M) nrow(unique(round(M, 10)))
        
        best <- NULL
        for (st in seq_len(n_start)) {
                E <- emb[[c("both", "conf", "comp")[min(st, 3L)]]]
                if (n_dist(E) < K) E <- emb$both
                lab <- if (K == 1L) rep(1L, N) else
                        stats::kmeans(E, centers = K, nstart = 1L, iter.max = 50L,
                                      algorithm = "MacQueen")$cluster
                R <- matrix(0, N, K); R[cbind(seq_len(N), lab)] <- 1
                Th <- crossprod(R, X) + 1e-10; Th <- Th / rowSums(Th)
                alpha <- pmax(Th * A_init, alpha_min)
                gm <- .gauss_mstep(Y, R, s2_min)
                pi_k <- pmax(colMeans(R), eps)
                trace <- numeric(0); converged <- FALSE
                for (it in seq_len(max_iter)) {
                        ld <- .dmm_logdens(tr, alpha); lg <- .gauss_logdens(Y, gm$mu, gm$s2)
                        L  <- ld + (w / tau) * lg + rep(log(pi_k), each = N)  # Holmes Eq. 12 + Gaussian channel
                        lse <- .lse_rows(L); R <- exp(L - lse)
                        trace[it] <- sum(lse)
                        if (it > 1L && abs(trace[it] - trace[it - 1L]) < tol * abs(trace[it])) {
                                converged <- TRUE; break
                        }
                        pi_k <- pmax(colMeans(R), eps)
                        for (k in seq_len(K))
                                alpha[k, ] <- .dmm_update_alpha(tr, R[, k], alpha[k, ],
                                                                alpha_min = alpha_min, A_max = A_max)
                        gm <- .gauss_mstep(Y, R, s2_min)
                }
                fit <- list(R = R, alpha = alpha, pi = pi_k, mu = gm$mu, s2 = gm$s2,
                            loglik = trace[length(trace)], trace = trace,
                            converged = converged, start = st)
                if (is.null(best) || fit$loglik > best$loglik) best <- fit
        }
        .new_pulse_dmm2(best, tr, Y, K, tau, w, colnames(X), colnames(Y), attr(X, "valid"))
}

# Assemble the two-channel fit. df counts alpha, Gaussian means and variances,
# and mixing weights.
.new_pulse_dmm2 <- function(fit, tr, Y, K, tau, w, colnames_X = NULL, colnames_Y = NULL,
                            valid = NULL) {
        L   <- tau * .dmm_logdens(tr, fit$alpha) + w * .gauss_logdens(Y, fit$mu, fit$s2) +
                rep(log(fit$pi), each = tr$N)
        R   <- exp(L - .lse_rows(L))
        df  <- K * tr$C + 2L * K * ncol(Y) + (K - 1L)
        BIC <- -2 * tau * fit$loglik + df * log(tr$N)
        EN  <- -sum(R[R > 0] * log(R[R > 0]))
        colnames(fit$alpha) <- colnames_X
        colnames(fit$mu) <- colnames(fit$s2) <- colnames_Y
        structure(list(U = R, cluster = max.col(R, ties.method = "first"),
                       alpha = fit$alpha, pi = fit$pi, mu = fit$mu, s2 = fit$s2,
                       K = K, tau = tau, w = w, loglik = fit$loglik, BIC = BIC,
                       ICL = BIC + 2 * EN, df = df,
                       concentration = rowSums(fit$alpha), limit = "dirichlet-multinomial",
                       channels = "composition+configuration",
                       trace = fit$trace, converged = fit$converged, valid = valid),
                  class = "pulse_dmm")
}

# Memberships for new rows under a two-channel fit.
.score_dmm2 <- function(fit, X_new, Y_new) {
        X_new <- as.matrix(X_new); Y_new <- as.matrix(Y_new)
        if (ncol(X_new) != ncol(fit$alpha) || ncol(Y_new) != ncol(fit$mu))
                stop("Column mismatch with the fitted model.", call. = FALSE)
        tr <- .dmm_triplets(X_new)
        L  <- fit$tau * .dmm_logdens(tr, fit$alpha) + fit$w * .gauss_logdens(Y_new, fit$mu, fit$s2) +
                rep(log(fit$pi), each = tr$N)
        lse <- .lse_rows(L); U <- exp(L - lse)
        list(U = U, cluster = max.col(U, ties.method = "first"), logpred = lse, loglik = sum(lse))
}
