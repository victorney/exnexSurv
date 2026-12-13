#include <RcppArmadillo.h>
#include <cmath>
#include <string>
// [[Rcpp::depends(RcppArmadillo)]]

namespace {

struct RngSuspendGuard {
  RngSuspendGuard() { PutRNGstate(); }
  ~RngSuspendGuard() { GetRNGstate(); }
};

double draw_inverse_gamma(double shape, double rate) {
  if (shape <= 0.0 || rate <= 0.0) {
    Rcpp::stop("Inverse-gamma parameters must be positive.");
  }
  return 1.0 / R::rgamma(shape, 1.0 / rate);
}

double draw_left_trunc_normal(double lower, double mean, double sd) {
  if (!std::isfinite(lower) || !std::isfinite(mean) || !std::isfinite(sd) || sd <= 0.0) {
    Rcpp::stop("Truncated normal parameters must be finite with sd > 0.");
  }

  double z_lower = (lower - mean) / sd;

  // Exponential rejection sampler (Robert, 1995) for far right tails
  if (z_lower > 5.0) {
    double alpha = 0.5 * (z_lower + std::sqrt(z_lower * z_lower + 4.0));
    for (;;) {
      double z = z_lower + R::exp_rand() / alpha;
      double diff = z - alpha;
      if (R::unif_rand() <= std::exp(-0.5 * diff * diff)) {
        double out = mean + sd * z;
        return out < lower ? lower : out;
      }
    }
  }

  double log_tail = R::pnorm5(z_lower, 0.0, 1.0, 0, 1);
  if (!std::isfinite(log_tail)) {
    return lower;
  }

  double u = R::runif(0.0, 1.0);
  if (u <= 0.0) {
    u = 1e-16;
  }

  double z = R::qnorm5(std::log(u) + log_tail, 0.0, 1.0, 0, 1);
  double out = mean + sd * z;
  if (!std::isfinite(out) || out < lower) {
    return lower;
  }
  return out;
}

arma::vec draw_normal_from_precision(const arma::mat& precision, const arma::vec& rhs) {
  if (rhs.n_elem == 0) {
    return arma::vec();
  }

  arma::mat precision_sym = 0.5 * (precision + precision.t());
  arma::mat chol_upper;
  if (!arma::chol(chol_upper, precision_sym)) {
    precision_sym.diag() += 1e-8;
    if (!arma::chol(chol_upper, precision_sym)) {
      Rcpp::stop("Failed to compute a stable Cholesky decomposition.");
    }
  }

  arma::vec tmp = arma::solve(arma::trimatl(chol_upper.t()), rhs);
  arma::vec z(rhs.n_elem);
  for (arma::uword i = 0; i < z.n_elem; ++i) {
    z(i) = R::rnorm(0.0, 1.0);
  }
  return arma::solve(arma::trimatu(chol_upper), tmp + z);
}

}  // namespace

//' Main Gibbs Sampler for EXNEX Survival Models
//'
//' Runs the data-augmented Gibbs sampler for Bayesian right-censored
//' log-normal survival models with optional covariates.
//'
//' @param time Positive finite follow-up times (length n).
//' @param event Event indicators (0 or 1, length n).
//' @param group Integer group ids from 1 to K (length n).
//' @param X Covariate matrix (n x P); can have 0 columns.
//' @param priors Optional named list of prior hyperparameters. Supported
//'   fields: \code{a_sigma}, \code{b_sigma}, \code{a_tau}, \code{b_tau},
//'   \code{p_mix} (in [0, 1]), \code{m_mu}, \code{v_mu}, \code{m_nex},
//'   \code{v_nex}, and \code{v_beta}. \code{p_mix}, \code{m_nex}, and
//'   \code{v_nex} can be scalar or length K.
//' @param pooling One of \code{"exnex"}, \code{"complete"}, or \code{"none"}.
//' @param verbose If \code{TRUE}, print progress every 10\% of iterations (or
//'   pass lines to \code{progress_hook}).
//' @param iter Total MCMC iterations.
//' @param warmup Warmup iterations to discard.
//' @param thin Keep every \code{thin}-th post-warmup draw.
//' @param chains Number of chains (kept for interface metadata).
//' @param chain_label Optional chain label for progress messages.
//' @param progress_hook Optional R callback taking one progress string.
//' @param keep_latent If \code{TRUE} and \code{pooling == "exnex"}, also return
//'   post-warmup draws of \code{z_1..z_K}, \code{mu}, and \code{tau2}.
//'
//' @return List with \code{draws}, \code{latent} (or \code{NULL}),
//'   \code{priors}, \code{iter}, \code{warmup}, \code{thin}, \code{chains},
//'   and \code{diagnostics}.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List cpp_exnex_gibbs(const arma::vec &time, const arma::vec &event,
                           const arma::vec &group, const arma::mat &X,
                           Rcpp::List priors, const std::string &pooling,
                           const bool verbose,
                           const int &iter, const int &warmup,
                           const int &thin,
                           const int &chains, const std::string &chain_label,
                           Rcpp::Nullable<Rcpp::Function> progress_hook = R_NilValue,
                           const bool keep_latent = false) {
  Rcpp::RNGScope scope;

  double a_sigma = 2.0;
  double b_sigma = 2.0;
  double a_tau = 2.0;
  double b_tau = 2.0;
  double p_mix = 0.5;
  double m_mu = 0.0;
  double v_mu = 1e4;
  double m_nex = 0.0;
  double v_nex = 1e4;
  double v_beta = 1e4;
  const double init_censor_offset = 0.1;

  if (pooling != "exnex" && pooling != "complete" && pooling != "none") {
    Rcpp::stop("pooling must be one of 'exnex', 'complete', 'none'.");
  }

  bool p_mix_vector = false;
  bool m_nex_vector = false;
  bool v_nex_vector = false;

  auto read_prior = [](const Rcpp::List& priors, const char* name, double default_value) {
    if (!priors.containsElementNamed(name)) {
      return default_value;
    }
    SEXP element = priors[name];
    if (Rf_isNull(element) || !Rf_isNumeric(element) || Rf_length(element) != 1) {
      Rcpp::stop(std::string("Prior '") + name + "' must be a single numeric value.");
    }
    double value = Rcpp::as<double>(element);
    if (!std::isfinite(value)) {
      Rcpp::stop(std::string("Prior '") + name + "' must be finite.");
    }
    return value;
  };

  a_sigma = read_prior(priors, "a_sigma", a_sigma);
  b_sigma = read_prior(priors, "b_sigma", b_sigma);
  a_tau = read_prior(priors, "a_tau", a_tau);
  b_tau = read_prior(priors, "b_tau", b_tau);
  m_mu = read_prior(priors, "m_mu", m_mu);
  v_mu = read_prior(priors, "v_mu", v_mu);
  v_beta = read_prior(priors, "v_beta", v_beta);

  if (a_sigma <= 0.0 || b_sigma <= 0.0 || a_tau <= 0.0 || b_tau <= 0.0) {
    Rcpp::stop("Inverse-gamma prior parameters must be positive.");
  }
  if (v_mu <= 0.0 || v_beta <= 0.0) {
    Rcpp::stop("Prior variances must be positive.");
  }

  const int n = static_cast<int>(time.n_elem);
  if (n == 0) {
    Rcpp::stop("time must have positive length.");
  }
  if (!time.is_finite() || arma::any(time <= 0)) {
    Rcpp::stop("All survival times must be positive and finite.");
  }
  if (iter <= 0) {
    Rcpp::stop("iter must be positive.");
  }
  if (warmup < 0) {
    Rcpp::stop("warmup must be non-negative.");
  }
  if (warmup >= iter) {
    Rcpp::stop("warmup must be strictly less than iter. Got iter=" +
               std::to_string(iter) + ", warmup=" + std::to_string(warmup));
  }
  if (thin < 1) {
    Rcpp::stop("thin must be a positive integer. Got thin=" + std::to_string(thin));
  }
  if (event.n_elem != static_cast<arma::uword>(n)) {
    Rcpp::stop("event must have the same length as time. Got time.n_elem=" +
               std::to_string(n) + ", event.n_elem=" + std::to_string(event.n_elem));
  }
  if (!event.is_finite() || arma::any((event != 0.0) % (event != 1.0))) {
    Rcpp::stop("event must contain only 0/1 values.");
  }
  if (group.n_elem != static_cast<arma::uword>(n)) {
    Rcpp::stop("group must have the same length as time. Got time.n_elem=" +
               std::to_string(n) + ", group.n_elem=" + std::to_string(group.n_elem));
  }
  if (!group.is_finite()) {
    Rcpp::stop("group must contain finite integer ids.");
  }
  if (X.n_rows != static_cast<arma::uword>(n)) {
    Rcpp::stop("X must have the same number of rows as time. Got time.n_elem=" +
               std::to_string(n) + ", X.n_rows=" + std::to_string(X.n_rows));
  }
  if (!X.is_finite()) {
    Rcpp::stop("X must not contain NA or infinite values.");
  }

  double min_group = arma::min(group);
  double max_group = arma::max(group);
  if (min_group < 1.0) {
    Rcpp::stop("All group values must be >= 1. Found minimum: " +
               std::to_string(min_group));
  }
  for (arma::uword i = 0; i < group.n_elem; ++i) {
    if (group(i) != std::floor(group(i))) {
      Rcpp::stop("Group must contain integer values only. Found non-integer: " +
                 std::to_string(group(i)) + " at position " + std::to_string(i + 1));
    }
  }
  if (max_group > static_cast<double>(n)) {
    Rcpp::stop("group ids must be between 1 and n.");
  }

  const int K = static_cast<int>(max_group);
  const int P = static_cast<int>(X.n_cols);
  const int n_post_warmup = iter - warmup;
  const int n_samples = (n_post_warmup + thin - 1) / thin;
  const int n_cols_out = K + P + 1;

  auto read_prior_vec = [&](const char* name, double default_value, bool& was_vector) {
    arma::vec out(K);
    if (!priors.containsElementNamed(name)) {
      out.fill(default_value);
      return out;
    }
    SEXP element = priors[name];
    if (Rf_isNull(element) || !Rf_isNumeric(element)) {
      Rcpp::stop(std::string("Prior '") + name +
                 "' must be a single numeric value or a numeric vector of "
                 "length K (one value per basket).");
    }
    if (Rf_length(element) == 1) {
      double value = Rcpp::as<double>(element);
      if (!std::isfinite(value)) {
        Rcpp::stop(std::string("Prior '") + name + "' must be finite.");
      }
      out.fill(value);
      return out;
    }
    if (Rf_length(element) == K) {
      out = Rcpp::as<arma::vec>(element);
      if (!out.is_finite()) {
        Rcpp::stop(std::string("Prior '") + name + "' must be finite.");
      }
      was_vector = true;
      return out;
    }
    Rcpp::stop(std::string("Prior '") + name + "' must be a single numeric "
               "value or a numeric vector of length K = " +
               std::to_string(K) + "; got length " +
               std::to_string(Rf_length(element)) + ".");
    return out;
  };

  arma::vec p_mix_vec = read_prior_vec("p_mix", p_mix, p_mix_vector);
  arma::vec m_nex_vec = read_prior_vec("m_nex", m_nex, m_nex_vector);
  arma::vec v_nex_vec = read_prior_vec("v_nex", v_nex, v_nex_vector);

  if (!p_mix_vector) p_mix = p_mix_vec(0);
  if (!m_nex_vector) m_nex = m_nex_vec(0);
  if (!v_nex_vector) v_nex = v_nex_vec(0);

  if (arma::any(p_mix_vec < 0.0) || arma::any(p_mix_vec > 1.0)) {
    Rcpp::stop("Prior mixture weight 'p_mix' must lie between 0 and 1 for every basket.");
  }
  if (arma::any(v_nex_vec <= 0.0)) {
    Rcpp::stop("Prior variance 'v_nex' must be positive for every basket.");
  }

  arma::vec log_time = arma::log(time);
  arma::uvec group_index = arma::conv_to<arma::uvec>::from(group - 1.0);

  arma::vec group_counts(K, arma::fill::zeros);
  for (int i = 0; i < n; ++i) {
    group_counts(group_index(i)) += 1.0;
  }

  arma::vec y_star = log_time;
  arma::uvec censored_index = arma::find(event == 0.0);
  if (!censored_index.is_empty()) {
    y_star.elem(censored_index) = log_time.elem(censored_index) + init_censor_offset;
  }

  arma::vec beta = arma::zeros<arma::vec>(P);
  arma::vec theta = arma::zeros<arma::vec>(K);
  arma::ivec z = arma::ones<arma::ivec>(K);

  double mu = arma::mean(y_star);
  for (int j = 0; j < K; ++j) {
    arma::uvec idx = arma::find(group_index == static_cast<arma::uword>(j));
    theta(j) = idx.is_empty() ? mu : arma::mean(y_star.elem(idx));
  }

  double sigma2 = arma::var(y_star);
  if (!std::isfinite(sigma2) || sigma2 <= 0.0) {
    sigma2 = 1.0;
  }

  double tau2 = arma::var(theta);
  if (!std::isfinite(tau2) || tau2 <= 0.0) {
    tau2 = 1.0;
  }

  arma::mat draws = arma::zeros<arma::mat>(n_samples, n_cols_out);
  const bool store_latent = keep_latent && (pooling == "exnex");
  arma::mat latent_mat;
  if (store_latent) {
    latent_mat.zeros(n_samples, K + 2);
  }

  arma::mat XtX;
  arma::mat beta_prior_precision;
  if (P > 0) {
    XtX = X.t() * X;
    beta_prior_precision = arma::eye(P, P) / v_beta;
  }

  std::vector<int> milestones;
  if ((verbose || progress_hook.isNotNull()) && iter >= 10) {
    for (int step = 1; step <= 10; ++step) {
      milestones.push_back(step * iter / 10);
    }
  }
  size_t milestone_idx = 0;
  std::string progress_prefix = "[exnexSurv pooling=" + pooling + "]";
  if (!chain_label.empty()) {
    progress_prefix = "[exnexSurv chain " + chain_label + " pooling=" + pooling + "]";
  }

  // Preallocate loop buffers
  arma::vec xb(n, arma::fill::zeros);
  arma::vec theta_by_obs(n);
  arma::vec resid(n);
  arma::vec subgroup_resid(n);
  arma::vec sum_R(K);
  arma::vec y_tilde(n);
  arma::mat beta_precision;
  arma::vec beta_rhs;
  arma::vec z_vec(K);

  for (int iter_idx = 0; iter_idx < iter; ++iter_idx) {
    if (milestone_idx < milestones.size() && (iter_idx + 1) == milestones[milestone_idx]) {
      std::string line = progress_prefix + " iteration " +
        std::to_string(iter_idx + 1) + "/" + std::to_string(iter) +
        " (" + std::to_string(10 * (milestone_idx + 1)) + "%)";
      if (progress_hook.isNotNull()) {
        Rcpp::Function hook(progress_hook);
        RngSuspendGuard rng_guard;
        hook(line);
      } else {
        Rprintf("%s\n", line.c_str());
      }
      ++milestone_idx;
    }

    if (P > 0) {
      xb = X * beta;
    } else {
      xb.zeros();
    }

    double sd_sigma = std::sqrt(sigma2);
    for (arma::uword h = 0; h < censored_index.n_elem; ++h) {
      arma::uword i = censored_index(h);
      double mean_i = theta(group_index(i)) + xb(i);
      y_star(i) = draw_left_trunc_normal(log_time(i), mean_i, sd_sigma);
    }

    theta_by_obs = theta.elem(group_index);
    resid = y_star - theta_by_obs - xb;

    double shape_sigma = a_sigma + 0.5 * n;
    double rate_sigma = b_sigma + 0.5 * arma::dot(resid, resid);
    sigma2 = draw_inverse_gamma(shape_sigma, rate_sigma);

    if (P > 0) {
      y_tilde = y_star - theta_by_obs;
      beta_precision = XtX / sigma2 + beta_prior_precision;
      beta_rhs = X.t() * y_tilde / sigma2;
      beta = draw_normal_from_precision(beta_precision, beta_rhs);
      xb = X * beta;
    }

    subgroup_resid = y_star - xb;
    sum_R.zeros();
    for (int i = 0; i < n; ++i) {
      sum_R(group_index(i)) += subgroup_resid(i);
    }

    if (pooling == "complete") {
      double precision = static_cast<double>(n) / sigma2 + 1.0 / v_mu;
      double variance = 1.0 / precision;
      double mean = variance * (arma::accu(subgroup_resid) / sigma2 + m_mu / v_mu);
      theta.fill(R::rnorm(mean, std::sqrt(variance)));
    } else if (pooling == "none") {
      for (int j = 0; j < K; ++j) {
        double precision = group_counts(j) / sigma2 + 1.0 / v_nex_vec(j);
        double variance = 1.0 / precision;
        double mean = variance * (sum_R(j) / sigma2 + m_nex_vec(j) / v_nex_vec(j));
        theta(j) = R::rnorm(mean, std::sqrt(variance));
      }
    } else {
      for (int j = 0; j < K; ++j) {
        double prior_mean = z(j) == 1 ? mu : m_nex_vec(j);
        double prior_var = z(j) == 1 ? tau2 : v_nex_vec(j);
        double precision = group_counts(j) / sigma2 + 1.0 / prior_var;
        double variance = 1.0 / precision;
        double mean = variance * (sum_R(j) / sigma2 + prior_mean / prior_var);
        theta(j) = R::rnorm(mean, std::sqrt(variance));
      }

      double sd_tau = std::sqrt(tau2);
      for (int j = 0; j < K; ++j) {
        if (p_mix_vec(j) <= 0.0) {
          z(j) = 0;
        } else if (p_mix_vec(j) >= 1.0) {
          z(j) = 1;
        } else {
          double log_w1 = std::log(p_mix_vec(j)) + R::dnorm4(theta(j), mu, sd_tau, 1);
          double log_w0 = std::log1p(-p_mix_vec(j)) +
            R::dnorm4(theta(j), m_nex_vec(j), std::sqrt(v_nex_vec(j)), 1);
          double max_log = std::max(log_w1, log_w0);
          double w1 = std::exp(log_w1 - max_log);
          double w0 = std::exp(log_w0 - max_log);
          z(j) = R::runif(0.0, 1.0) < (w1 / (w1 + w0)) ? 1 : 0;
        }
      }

      z_vec = arma::conv_to<arma::vec>::from(z);
      double k_exchangeable = arma::accu(z_vec);
      double sum_theta_ex = arma::dot(z_vec, theta);

      double mu_precision = k_exchangeable / tau2 + 1.0 / v_mu;
      double mu_variance = 1.0 / mu_precision;
      double mu_mean = mu_variance * (sum_theta_ex / tau2 + m_mu / v_mu);
      mu = R::rnorm(mu_mean, std::sqrt(mu_variance));

      double shape_tau = a_tau + 0.5 * k_exchangeable;
      double rate_tau = b_tau + 0.5 * arma::dot(z_vec, arma::square(theta - mu));
      tau2 = draw_inverse_gamma(shape_tau, rate_tau);
    }

    int post_idx = iter_idx - warmup;
    if (post_idx >= 0 && (post_idx % thin) == 0) {
      int draw_idx = post_idx / thin;
      draws(draw_idx, arma::span(0, K - 1)) = theta.t();
      if (P > 0) {
        draws(draw_idx, arma::span(K, K + P - 1)) = beta.t();
      }
      draws(draw_idx, K + P) = sigma2;

      if (store_latent) {
        for (int j = 0; j < K; ++j) {
          latent_mat(draw_idx, j) = static_cast<double>(z(j));
        }
        latent_mat(draw_idx, K) = mu;
        latent_mat(draw_idx, K + 1) = tau2;
      }
    }
  }

  Rcpp::NumericMatrix draws_out = Rcpp::wrap(draws);
  Rcpp::CharacterVector col_names(n_cols_out);
  int col_idx = 0;
  for (int k = 0; k < K; ++k) {
    col_names[col_idx++] = "theta_" + std::to_string(k + 1);
  }
  for (int p = 0; p < P; ++p) {
    col_names[col_idx++] = "beta_" + std::to_string(p + 1);
  }
  col_names[col_idx] = "sigma2";
  Rcpp::colnames(draws_out) = col_names;

  Rcpp::RObject latent_out = R_NilValue;
  if (store_latent) {
    Rcpp::NumericMatrix lm = Rcpp::wrap(latent_mat);
    Rcpp::CharacterVector lat_names(K + 2);
    for (int k = 0; k < K; ++k) {
      lat_names[k] = "z_" + std::to_string(k + 1);
    }
    lat_names[K] = "mu";
    lat_names[K + 1] = "tau2";
    Rcpp::colnames(lm) = lat_names;
    latent_out = lm;
  }

  Rcpp::List resolved_priors = Rcpp::List::create(
    Rcpp::Named("a_sigma") = a_sigma,
    Rcpp::Named("b_sigma") = b_sigma,
    Rcpp::Named("a_tau") = a_tau,
    Rcpp::Named("b_tau") = b_tau,
    Rcpp::Named("p_mix") = p_mix,
    Rcpp::Named("m_mu") = m_mu,
    Rcpp::Named("v_mu") = v_mu,
    Rcpp::Named("m_nex") = m_nex,
    Rcpp::Named("v_nex") = v_nex,
    Rcpp::Named("v_beta") = v_beta
  );

  // Rebuild vector priors as plain R vectors (arma::vec adds a dim attribute)
  if (p_mix_vector) {
    Rcpp::NumericVector pv(p_mix_vec.begin(), p_mix_vec.end());
    resolved_priors["p_mix"] = pv;
  }
  if (m_nex_vector) {
    Rcpp::NumericVector nv(m_nex_vec.begin(), m_nex_vec.end());
    resolved_priors["m_nex"] = nv;
  }
  if (v_nex_vector) {
    Rcpp::NumericVector vv(v_nex_vec.begin(), v_nex_vec.end());
    resolved_priors["v_nex"] = vv;
  }

  Rcpp::List diagnostics = Rcpp::List::create(
    Rcpp::Named("n_obs") = n,
    Rcpp::Named("n_groups") = K,
    Rcpp::Named("n_covariates") = P,
    Rcpp::Named("n_censored") = arma::sum(1 - event),
    Rcpp::Named("n_observed") = arma::sum(event),
    Rcpp::Named("pooling") = pooling,
    Rcpp::Named("resolved_priors") = resolved_priors
  );

  return Rcpp::List::create(
    Rcpp::Named("draws") = draws_out,
    Rcpp::Named("latent") = latent_out,
    Rcpp::Named("priors") = priors,
    Rcpp::Named("iter") = iter,
    Rcpp::Named("warmup") = warmup,
    Rcpp::Named("thin") = thin,
    Rcpp::Named("chains") = chains,
    Rcpp::Named("diagnostics") = diagnostics
  );
}
