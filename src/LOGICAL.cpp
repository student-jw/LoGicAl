#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

arma::uvec create_idx_odd(int ik, int k, int k2, const std::vector<int>& groups) {
    arma::uvec idx;
    for (int group : groups) {
        idx = arma::join_cols(idx, arma::regspace<arma::uvec>(ik * k, (ik + 1) * k - 1) + group * k2);
    }
    return idx;
}

arma::uvec create_idx_even(int ik, int k, int k2, const std::vector<int>& groups) {
    arma::uvec idx;
    for (int group : groups) {
        idx = arma::join_cols(idx, arma::regspace<arma::uvec>(ik, k, ik + (k - 1) * k) + group * k2);
    }
    return idx;
}

arma::uvec find_idx_ancestry(int ik, arma::uvec& z) {
  arma::uvec idx;
  idx = arma::find(z == (unsigned)(ik + 1));
  return idx;
}

arma::uvec find_idx_genotype(int ia, arma::vec& genotype) {
  arma::uvec idx;
  idx = arma::find(genotype == ia);
  return idx;
}

arma::uvec find_idx_ancestry_genotype(int ik, int ia, arma::uvec& z, arma::vec& g) {
  arma::uvec idx;
  idx = arma::find((z == (unsigned)(ik + 1)) && (g == ia));
  return idx;
}

// [[Rcpp::export]]
arma::mat compute_coef(arma::mat& pi_1, arma::mat& pi_2, arma::mat& gl) {
  int n = pi_1.n_rows;
  int k = pi_1.n_cols;

  arma::mat coef(n, k * k * 4, fill::zeros);

  for (int i = 0; i < n; ++i) {
      for (int u = 0; u < k; ++u) {
          for (int v = 0; v < k; ++v) {
              for (int w = 0; w < 4; ++w) {
                  coef(i, w * k * k + v * k + u) = pi_1(i, u) * pi_2(i, v) * gl(i, w);
              }
          }
      }
  }

  return coef;
}

// [[Rcpp::export]]
arma::mat compute_pi_pi(arma::mat& pi_1, arma::mat& pi_2) {
  int n = pi_1.n_rows;
  int k = pi_1.n_cols;

  arma::mat pi_pi(n, k * k, fill::zeros);

  for (int i = 0; i < n; ++i) {
      for (int u = 0; u < k; ++u) {
          for (int v = 0; v < k; ++v) {
              pi_pi(i, v * k + u) = pi_1(i, u) * pi_2(i, v);
          }
      }
  }

  return pi_pi;
}

// [[Rcpp::export]]
arma::vec fixptfn_pl(arma::vec& par, arma::mat& coef) {
  int n = coef.n_rows;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::vec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t());
  arma::vec par_one_minus_par_outer = vectorise(par * one_minus_par.t());
  arma::vec one_minus_par_par_outer = vectorise(one_minus_par * par.t());
  arma::vec par_outer = vectorise(par * par.t());

  arma::rowvec par_comp(4 * k2);
  par_comp.subvec(0 * k2, 1 * k2 - 1) = one_minus_par_outer.t();
  par_comp.subvec(1 * k2, 2 * k2 - 1) = par_one_minus_par_outer.t();
  par_comp.subvec(2 * k2, 3 * k2 - 1) = one_minus_par_par_outer.t();
  par_comp.subvec(3 * k2, 4 * k2 - 1) = par_outer.t();

  arma::mat phi = coef.each_row() % par_comp;
  arma::vec phi_rowsum = arma::sum(phi, 1);
  phi.each_col() /= phi_rowsum;

  arma::vec new_par(k);
  for (int ik = 0; ik < k; ++ik) {
    arma::uvec idx1 = create_idx_odd(ik, k, k2, {2, 3});
    arma::uvec idx2 = create_idx_even(ik, k, k2, {1, 3});
    arma::uvec idx3 = create_idx_odd(ik, k, k2, {0, 1, 2, 3});
    arma::uvec idx4 = create_idx_even(ik, k, k2, {0, 1, 2, 3});

    double num = arma::accu(phi.cols(idx1)) + arma::accu(phi.cols(idx2));
    double den = arma::accu(phi.cols(idx3)) + arma::accu(phi.cols(idx4));

    new_par(ik) = num / den;
  }

  return new_par;
}

// [[Rcpp::export]]
double objfn_pl(arma::vec& par, arma::mat& coef) {
  int n = coef.n_rows;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::vec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t());
  arma::vec par_one_minus_par_outer = vectorise(par * one_minus_par.t());
  arma::vec one_minus_par_par_outer = vectorise(one_minus_par * par.t());
  arma::vec par_outer = vectorise(par * par.t());

  arma::rowvec par_comp(4 * k2);
  par_comp.subvec(0 * k2, 1 * k2 - 1) = one_minus_par_outer.t();
  par_comp.subvec(1 * k2, 2 * k2 - 1) = par_one_minus_par_outer.t();
  par_comp.subvec(2 * k2, 3 * k2 - 1) = one_minus_par_par_outer.t();
  par_comp.subvec(3 * k2, 4 * k2 - 1) = par_outer.t();

  arma::mat phi = coef.each_row() % par_comp;
  arma::vec phi_rowsum = arma::sum(phi, 1);

  return -sum(log(phi_rowsum));
}

// [[Rcpp::export]]
arma::vec fixptfn_al(arma::vec& par, arma::uvec& z_1, arma::uvec& z_2, arma::mat& gl) {
  int n = gl.n_rows;
  int k = par.n_elem;

  arma::vec one_minus_par = 1.0 - par;

  arma::mat phi(n, 4, fill::zeros);

  for (int i = 0; i < n; ++i) {
    unsigned u = z_1[i] - 1;
    unsigned v = z_2[i] - 1;

    double pu = par[u];
    double pv = par[v];
    double qu = one_minus_par[u];
    double qv = one_minus_par[v];

    phi(i, 0) = qu * qv * gl(i, 0);
    phi(i, 1) = pu * qv * gl(i, 1);
    phi(i, 2) = qu * pv * gl(i, 2);
    phi(i, 3) = pu * pv * gl(i, 3);
  }

  arma::vec phi_rowsum = arma::sum(phi, 1);
  phi.each_col() /= phi_rowsum;

  arma::vec new_par(k);
  for (int ik = 0; ik < k; ++ik) {
    arma::uvec idx1 = find_idx_ancestry(ik, z_1);
    arma::uvec idx2 = find_idx_ancestry(ik, z_2);

    double num = arma::accu(phi(idx1, arma::uvec{1})) + arma::accu(phi(idx1, arma::uvec{3})) + arma::accu(phi(idx2, arma::uvec{2})) + arma::accu(phi(idx2, arma::uvec{3}));
    double den = arma::accu(phi.rows(idx1)) + arma::accu(phi.rows(idx2));

    new_par(ik) = num / den;
  }

  return new_par;
}

// [[Rcpp::export]]
double objfn_al(arma::vec& par, arma::uvec& z_1, arma::uvec& z_2, arma::mat& gl) {
  int n = gl.n_rows;
  int k = par.n_elem;

  arma::vec one_minus_par = 1.0 - par;

  arma::mat phi(n, 4, fill::zeros);

  for (int i = 0; i < n; ++i) {
    unsigned u = z_1[i] - 1;
    unsigned v = z_2[i] - 1;

    double pu = par[u];
    double pv = par[v];
    double qu = one_minus_par[u];
    double qv = one_minus_par[v];

    phi(i, 0) = qu * qv * gl(i, 0);
    phi(i, 1) = pu * qv * gl(i, 1);
    phi(i, 2) = qu * pv * gl(i, 2);
    phi(i, 3) = pu * pv * gl(i, 3);
  }

  arma::vec phi_rowsum = arma::sum(phi, 1);

  return -sum(log(phi_rowsum));
}

// [[Rcpp::export]]
arma::vec fixptfn_pg(arma::vec& par, arma::mat& pi_pi, arma::vec& genotype) {
  int n = genotype.n_elem;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::rowvec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t()).t();
  arma::rowvec par_one_minus_par_outer = vectorise(par * one_minus_par.t()).t();
  arma::rowvec one_minus_par_par_outer = vectorise(one_minus_par * par.t()).t();
  arma::rowvec par_outer = vectorise(par * par.t()).t();

  arma::mat par_comp_odd(n, k2);
  arma::mat par_comp_even(n, k2);

  for (int i = 0; i < n; ++i) {
    if (genotype[i] == 0) {
      par_comp_odd.row(i) = 0.5 * one_minus_par_outer;
      par_comp_even.row(i) = 0.5 * one_minus_par_outer;
    } else if (genotype[i] == 1) {
      par_comp_odd.row(i) = par_one_minus_par_outer;
      par_comp_even.row(i) = one_minus_par_par_outer;
    } else if (genotype[i] == 2) {
      par_comp_odd.row(i) = 0.5 * par_outer;
      par_comp_even.row(i) = 0.5 * par_outer;
    }
  }

  arma::mat phi_odd = pi_pi % par_comp_odd;
  arma::mat phi_even = pi_pi % par_comp_even;
  arma::mat phi = phi_odd + phi_even;
  arma::vec phi_rowsum = arma::sum(phi, 1);

  phi_odd.each_col() /= phi_rowsum;
  phi_even.each_col() /= phi_rowsum;
  phi.each_col() /= phi_rowsum;

  arma::uvec idx0 = find_idx_genotype(0, genotype);
  arma::uvec idx1 = find_idx_genotype(1, genotype);
  arma::uvec idx2 = find_idx_genotype(2, genotype);

  arma::vec new_par(k);
  for (int ik = 0; ik < k; ++ik) {
    arma::uvec idx3 = create_idx_odd(ik, k, k2, {0});
    arma::uvec idx4 = create_idx_even(ik, k, k2, {0});

    double num = arma::accu(phi_even(idx1, idx3)) + arma::accu(phi(idx2, idx3)) + arma::accu(phi_odd(idx1, idx4)) + arma::accu(phi(idx2, idx4));
    double den = arma::accu(phi.cols(idx3)) + arma::accu(phi.cols(idx4));

    new_par(ik) = num / den;
  }

  return new_par;
}

// [[Rcpp::export]]
double objfn_pg(arma::vec& par, arma::mat& pi_pi, arma::vec& genotype) {
  int n = genotype.n_elem;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::rowvec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t()).t();
  arma::rowvec par_one_minus_par_outer = vectorise(par * one_minus_par.t()).t();
  arma::rowvec one_minus_par_par_outer = vectorise(one_minus_par * par.t()).t();
  arma::rowvec par_outer = vectorise(par * par.t()).t();

  arma::mat par_comp(n, k2);

  for (int i = 0; i < n; ++i) {
    if (genotype[i] == 0) {
      par_comp.row(i) = one_minus_par_outer;
    } else if (genotype[i] == 1) {
      par_comp.row(i) = par_one_minus_par_outer + one_minus_par_par_outer;
    } else if (genotype[i] == 2) {
      par_comp.row(i) = par_outer;
    }
  }

  arma::mat phi = pi_pi % par_comp;
  arma::vec phi_rowsum = arma::sum(phi, 1);

  return -sum(log(phi_rowsum));
}

// [[Rcpp::export]]
arma::vec fixptfn_ag(arma::vec& par, arma::uvec& z_1, arma::uvec& z_2, arma::vec& genotype) {
  int n = genotype.n_elem;
  int k = par.n_elem;

  arma::vec one_minus_par = 1.0 - par;

  arma::vec phi_odd(n);
  arma::vec phi_even(n);

  for (int i = 0; i < n; ++i) {
    unsigned u = z_1[i] - 1;
    unsigned v = z_2[i] - 1;

    if (genotype[i] == 0) {
      phi_odd[i] = 0.5 * one_minus_par[u] * one_minus_par[v];
      phi_even[i] = 0.5 * one_minus_par[u] * one_minus_par[v];
    } else if (genotype[i] == 1) {
      phi_odd[i] = par[u] * one_minus_par[v];
      phi_even[i] = one_minus_par[u] * par[v];
    } else if (genotype[i] == 2) {
      phi_odd[i] = 0.5 * par[u] * par[v];
      phi_even[i] = 0.5 * par[u] * par[v];
    }
  }

  arma::vec phi = phi_odd + phi_even;

  phi_odd /= phi;
  phi_even /= phi;
  phi /= phi;

  arma::vec new_par(k);
  for (int ik = 0; ik < k; ++ik) {
    arma::uvec idx11 = find_idx_ancestry_genotype(ik, 1, z_1, genotype);
    arma::uvec idx21 = find_idx_ancestry_genotype(ik, 2, z_1, genotype);
    arma::uvec idx12 = find_idx_ancestry_genotype(ik, 1, z_2, genotype);
    arma::uvec idx22 = find_idx_ancestry_genotype(ik, 2, z_2, genotype);

    arma::uvec idx3 = find_idx_ancestry(ik, z_1);
    arma::uvec idx4 = find_idx_ancestry(ik, z_2);

    double num = arma::accu(phi_odd(idx11)) + arma::accu(phi(idx21)) + arma::accu(phi_even(idx12)) + arma::accu(phi(idx22));
    double den = arma::accu(phi(idx3)) + arma::accu(phi(idx4));

    if (den <= 0.0) {
      new_par(ik) = 0.0;
    } else {
      new_par(ik) = num / den;
    }
  }

  return new_par;
}

// [[Rcpp::export]]
double objfn_ag(arma::vec& par, arma::uvec& z_1, arma::uvec& z_2, arma::vec& genotype) {
  int n = genotype.n_elem;
  int k = par.n_elem;

  arma::vec one_minus_par = 1.0 - par;

  arma::vec phi_rowsum(n);
  for (int i = 0; i < n; ++i) {
    unsigned u = z_1[i] - 1;
    unsigned v = z_2[i] - 1;

    if (genotype[i] == 0) {
      phi_rowsum[i] = one_minus_par[u] * one_minus_par[v];
    } else if (genotype[i] == 1) {
      phi_rowsum[i] = par[u] * one_minus_par[v] + one_minus_par[u] * par[v];
    } else if (genotype[i] == 2) {
      phi_rowsum[i] = par[u] * par[v];
    }
  }

  return -sum(log(phi_rowsum));
}

// [[Rcpp::export]]
arma::vec fixptfn_phase_pg(arma::vec& par, arma::mat& pi_pi, arma::vec& h_1, arma::vec& h_2) {
  int n = pi_pi.n_rows;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::rowvec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t()).t();
  arma::rowvec par_one_minus_par_outer = vectorise(par * one_minus_par.t()).t();
  arma::rowvec one_minus_par_par_outer = vectorise(one_minus_par * par.t()).t();
  arma::rowvec par_outer = vectorise(par * par.t()).t();

  arma::mat par_comp(n, k2);

  for (int i = 0; i < n; ++i) {
    if (h_1[i] == 0 && h_2[i] == 0) {
      par_comp.row(i) = one_minus_par_outer;
    } else if (h_1[i] == 1 && h_2[i] == 0) {
      par_comp.row(i) = par_one_minus_par_outer;
    } else if (h_1[i] == 0 && h_2[i] == 1) {
      par_comp.row(i) = one_minus_par_par_outer;
    } else if (h_1[i] == 1 && h_2[i] == 1) {
      par_comp.row(i) = par_outer;
    }
  }

  arma::mat phi = pi_pi % par_comp;
  arma::vec phi_rowsum = arma::sum(phi, 1);
  phi.each_col() /= phi_rowsum;

  arma::uvec idx00 = arma::find(h_1 == 0 && h_2 == 0);
  arma::uvec idx10 = arma::find(h_1 == 1 && h_2 == 0);
  arma::uvec idx01 = arma::find(h_1 == 0 && h_2 == 1);
  arma::uvec idx11 = arma::find(h_1 == 1 && h_2 == 1);

  arma::vec new_par(k);
  for (int ik = 0; ik < k; ++ik) {
    arma::uvec idx3 = create_idx_odd(ik, k, k2, {0});
    arma::uvec idx4 = create_idx_even(ik, k, k2, {0});

    double num = arma::accu(phi(idx01, idx3)) + arma::accu(phi(idx11, idx3)) + arma::accu(phi(idx10, idx4)) + arma::accu(phi(idx11, idx4));
    double den = arma::accu(phi.cols(idx3)) + arma::accu(phi.cols(idx4));

    new_par(ik) = num / den;
  }

  return new_par;
}

// [[Rcpp::export]]
double objfn_phase_pg(arma::vec& par, arma::mat& pi_pi, arma::vec& h_1, arma::vec& h_2) {
  int n = pi_pi.n_rows;
  int k = par.n_elem;
  int k2 = k * k;

  arma::vec one_minus_par = 1.0 - par;
  arma::rowvec one_minus_par_outer = vectorise(one_minus_par * one_minus_par.t()).t();
  arma::rowvec par_one_minus_par_outer = vectorise(par * one_minus_par.t()).t();
  arma::rowvec one_minus_par_par_outer = vectorise(one_minus_par * par.t()).t();
  arma::rowvec par_outer = vectorise(par * par.t()).t();

  arma::mat par_comp(n, k2);

  for (int i = 0; i < n; ++i) {
    if (h_1[i] == 0 && h_2[i] == 0) {
      par_comp.row(i) = one_minus_par_outer;
    } else if (h_1[i] == 1 && h_2[i] == 0) {
      par_comp.row(i) = par_one_minus_par_outer;
    } else if (h_1[i] == 0 && h_2[i] == 1) {
      par_comp.row(i) = one_minus_par_par_outer;
    } else if (h_1[i] == 1 && h_2[i] == 1) {
      par_comp.row(i) = par_outer;
    }
  }

  arma::mat phi = pi_pi % par_comp;
  arma::vec phi_rowsum = arma::sum(phi, 1);

  return -sum(log(phi_rowsum));
}