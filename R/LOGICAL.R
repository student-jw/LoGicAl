#' @title LoGicAl: Local ancestry and genotype calling uncertainty-aware
#' ancestry-specific allele frequency estimation from admixed samples
#'
#' @description This function estimates ancestry-specific allele frequencies
#' from admixed samples using a squared iterative method for accelerating
#' EM algorithm (SQUAREM), simultaneously adjusting for uncertainty from
#' upstream local ancestry calling and genotype calling.
#' Alternative implementations further leverage phasing information.
#'
#' @param pi1 Matrix of local ancestry assignment probabilities for haplotype 1
#' @param pi2 Matrix of local ancestry assignment probabilities for haplotype 2
#' @param z1 Vector of inferred local ancestry labels for haplotype 1
#' @param z2 Vector of inferred local ancestry labels for haplotype 2
#' @param gl Matrix of genotype likelihoods
#' @param g Vector of best-guess genotype calls (0, 1, 2)
#' @param h1 Vector of observed alleles for haplotype 1 (0, 1)
#' @param h2 Vector of observed alleles for haplotype 2 (0, 1)
#' @param method Method to use for estimation, depending on types of input data.
#' Options are:
#'   \code{"pl"} - local ancestry assignment probabilities + genotype likelihoods
#'   \code{"al"} - inferred local ancestry labels + genotype likelihoods
#'   \code{"pg"} - local ancestry assignment probabilities + best-guess genotype calls
#'   \code{"ag"} - inferred local ancestry labels + best-guess genotype calls
#'   \code{"phase_pg"} - local ancestry assignment probabilities + phased genotype calls
#'   \code{"phase_ag"} - inferred local ancestry labels + phased genotype calls
#' @param par0 Vector of initial parameter values. If NULL, will be initialized as uniform frequencies.
#' @param maxiter Integer denoting the maximum number of iterations for the algorithm. Default is 1000.
#' @param tol Scalar denoting convergence tolerance for the algorithm. Default is 1e-7.
#'
#' @return Ancestry-specific allele frequency estimates of each ancestral population.
#'
#' @references
#' Varadhan, Ravi and Roland, Christophe (2008).
#'   "Simple and globally convergent methods for accelerating the convergence of any EM algorithm."
#'   *Scandinavian Journal of Statistics*, 35(2):335-353.
#'
#' Du, Yu and Varadhan, Ravi (2020).
#'   "SQUAREM: An R package for off-the-shelf acceleration of EM, MM and other EM-like monotone algorithms."
#'   *Journal of Statistical Software*, 92:1-41.
#'
#' Wang, Jiongming and Zöllner, Sebastian (2025).
#'   "LoGicAl: Local ancestry and genotype calling uncertainty-aware ancestry-specific allele frequency estimation from admixed samples."
#'   *bioRxiv*.
#'
#' @importFrom SQUAREM squarem
#'
#' @export
run_logical <- function(
  pi1,
  pi2,
  z1,
  z2,
  gl,
  g,
  h1,
  h2,
  method = c("pl", "al", "pg", "ag", "phase_pg", "phase_ag"),
  par0 = NULL,
  maxiter = 1000,
  tol = 1e-7
) {
  method <- match.arg(method)

  get_npop <- function(method) {
    if (method %in% c("pl", "pg", "phase_pg")) {
      ncol(pi1)
    } else {
      length(unique(c(z1, z2)))
    }
  }

  if (is.null(par0)) {
    npop <- get_npop(method)
    par0 <- rep(1 / npop, npop)
  }

  run_squarem <- function(fixptfn, objfn, ...) {
    squarem(
      par = par0,
      fixptfn = fixptfn,
      objfn = objfn,
      control = list(maxiter = maxiter, tol = tol),
      ...
    )
  }

  est <- switch(
    method,

    "pl" = {
      coef <- compute_coef(pi1, pi2, gl)
      run_squarem(
        fixptfn = fixptfn_pl,
        objfn = objfn_pl,
        coef = coef
      )
    },

    "al" = {
      run_squarem(
        fixptfn = fixptfn_al,
        objfn = objfn_al,
        z_1 = z1,
        z_2 = z2,
        gl = gl
      )
    },

    "pg" = {
      pi_pi <- compute_pi_pi(pi1, pi2)
      run_squarem(
        fixptfn = fixptfn_pg,
        objfn = objfn_pg,
        pi_pi = pi_pi,
        genotype = g
      )
    },

    "ag" = {
      run_squarem(
        fixptfn = fixptfn_ag,
        objfn = objfn_ag,
        z_1 = z1,
        z_2 = z2,
        genotype = g
      )
    },

    "phase_pg" = {
      pi_pi <- compute_pi_pi(pi1, pi2)
      run_squarem(
        fixptfn = fixptfn_phase_pg,
        objfn = objfn_phase_pg,
        pi_pi = pi_pi,
        h_1 = h1,
        h_2 = h2
      )
    },

    "phase_ag" = {
      z <- c(z1, z2)
      h <- c(h1, h2)
      sapply(1:npop, function(x) sum(z == x & h == 1) / sum(z == x))
    }
  )

  return(est)
}
