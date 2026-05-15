// Baseline Bayesian hierarchical GEV with per-region partial pooling.
// Renard 2011 form on index-flood-normalized AMS.
//
// Per gauge i in region r:
//   q_ij ~ GEV(mu_i, sigma_i, xi_i)
//   mu_i ~ Normal(mu_r, sigma_mu_r)
//   log(sigma_i) ~ Normal(log_sigma_r, sigma_lsigma_r)
//   xi_i ~ Normal(xi_r, sigma_xi_r)
//
// Per region r (the partial-pool targets):
//   mu_r ~ Normal(1.0, 0.5)
//   sigma_r ~ Half-Normal(0, 0.5)
//   xi_r ~ Normal(0, 0.3)
//
// The per-region precisions (FITTED in this baseline):
//   sigma_mu_r ~ Half-Cauchy(0, 1)
//   sigma_lsigma_r ~ Half-Cauchy(0, 1)
//   sigma_xi_r ~ Half-Cauchy(0, 1)
//
// Non-centered parameterization for per-gauge effects (improves NUTS geometry).

functions {
  // GEV log-pdf. For numerical stability handle xi ~ 0 (Gumbel limit) separately.
  real gev_lpdf(real y, real mu, real sigma, real xi) {
    real z = (y - mu) / sigma;
    if (abs(xi) < 1e-7) {
      // Gumbel limit
      return -log(sigma) - z - exp(-z);
    } else {
      real t = 1 + xi * z;
      if (t <= 0) return negative_infinity();  // support boundary
      real log_t = log(t);
      return -log(sigma) - (1 + 1/xi) * log_t - exp(-log_t / xi);
    }
  }
}

data {
  int<lower=1> N;                       // total AMS observations
  int<lower=1> G;                       // number of gauges
  int<lower=1> R;                       // number of regions
  array[N] real q;                       // index-flood-normalized AMS
  array[N] int<lower=1, upper=G> gauge_idx;
  array[G] int<lower=1, upper=R> region_of_gauge;
}

parameters {
  // Region-level hyperparameters
  vector[R] mu_r_raw;                    // non-centered: mu_r = 1.0 + 0.5 * mu_r_raw
  vector[R] log_sigma_r_raw;             // non-centered: log_sigma_r = -0.7 + 0.5 * raw  (sigma_r ~ 0.5)
  vector[R] xi_r_raw;                    // non-centered: xi_r = 0 + 0.3 * raw

  // Per-region pool sd's (this is what gets fitted in baseline / fixed structurally in test)
  vector<lower=0>[R] sigma_mu_r;
  vector<lower=0>[R] sigma_lsigma_r;
  vector<lower=0>[R] sigma_xi_r;

  // Per-gauge non-centered deviations
  vector[G] mu_i_z;
  vector[G] log_sigma_i_z;
  vector[G] xi_i_z;
}

transformed parameters {
  vector[R] mu_r = 1.0 + 0.5 * mu_r_raw;
  vector[R] log_sigma_r = -0.7 + 0.5 * log_sigma_r_raw;     // exp(-0.7) ≈ 0.5
  vector[R] xi_r = 0.3 * xi_r_raw;

  vector[G] mu_i;
  vector[G] log_sigma_i;
  vector[G] xi_i;

  for (g in 1:G) {
    int r = region_of_gauge[g];
    mu_i[g] = mu_r[r] + sigma_mu_r[r] * mu_i_z[g];
    log_sigma_i[g] = log_sigma_r[r] + sigma_lsigma_r[r] * log_sigma_i_z[g];
    xi_i[g] = xi_r[r] + sigma_xi_r[r] * xi_i_z[g];
  }
}

model {
  // Hyperpriors (regional level)
  mu_r_raw ~ std_normal();
  log_sigma_r_raw ~ std_normal();
  xi_r_raw ~ std_normal();

  // Per-region pool sd's — Half-Cauchy(0, 1) per pre-reg
  sigma_mu_r ~ cauchy(0, 1);
  sigma_lsigma_r ~ cauchy(0, 1);
  sigma_xi_r ~ cauchy(0, 1);

  // Per-gauge non-centered deviations
  mu_i_z ~ std_normal();
  log_sigma_i_z ~ std_normal();
  xi_i_z ~ std_normal();

  // Likelihood: GEV per observation
  for (n in 1:N) {
    int g = gauge_idx[n];
    target += gev_lpdf(q[n] | mu_i[g], exp(log_sigma_i[g]), xi_i[g]);
  }
}

generated quantities {
  vector<lower=0>[R] tau_mu_r;
  vector<lower=0>[R] tau_lsigma_r;
  vector<lower=0>[R] tau_xi_r;
  for (r in 1:R) {
    tau_mu_r[r] = 1.0 / square(sigma_mu_r[r]);
    tau_lsigma_r[r] = 1.0 / square(sigma_lsigma_r[r]);
    tau_xi_r[r] = 1.0 / square(sigma_xi_r[r]);
  }
}
