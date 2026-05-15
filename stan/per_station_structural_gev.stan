// Per-station structural-prior model.
// Per PRE_REGISTRATION_HYDROLOGY_PER_STATION.md §3 (LOCKED 2026-05-11).
//
//   q_ij ~ GEV(mu_i, sigma_i, xi_i)
//   mu_i ~ Normal(alpha_mu + beta_mu * c_i, tau_mu)        // STRUCTURAL per-station on mu
//   log(sigma_i) ~ Normal(log_sigma_r, sigma_lsigma_r)      // per-region partial pool (Renard form retained)
//   xi_i ~ Normal(xi_r, sigma_xi_r)
//
// Hyperpriors (fixed; same form as probe 1 baseline):
//   log_sigma_r ~ Normal(-0.7, 0.5)
//   xi_r ~ Normal(0, 0.3)
//   sigma_lsigma_r, sigma_xi_r ~ Half-Cauchy(0, 1)
//   alpha_mu ~ Normal(1.0, 0.5)
//   beta_mu  ~ Normal(0, 0.5)                       // centered at NULL effect (null-favored)
//   tau_mu   ~ Half-Normal(0, 0.3)
//
// Non-centered parameterization for all per-gauge effects.
//
// Held-out data is passed in data block but NOT in likelihood. generated_quantities computes
// log_lik_test = log p(q_test | structural posterior) per held-out AMS row, via posterior-predictive
// Monte Carlo (one draw per posterior sample).

functions {
  real gev_lpdf(real y, real mu, real sigma, real xi) {
    real z = (y - mu) / sigma;
    if (abs(xi) < 1e-7) {
      return -log(sigma) - z - exp(-z);
    } else {
      real t = 1 + xi * z;
      if (t <= 0) return negative_infinity();
      real log_t = log(t);
      return -log(sigma) - (1 + 1/xi) * log_t - exp(-log_t / xi);
    }
  }
}

data {
  // Training data
  int<lower=1> N_train;
  int<lower=1> G_train;
  int<lower=1> R;
  array[N_train] real q_train;
  array[N_train] int<lower=1, upper=G_train> gauge_train_idx;
  array[G_train] int<lower=1, upper=R> region_of_train_gauge;
  array[G_train] real c_train;       // covariate per training gauge (z-scored CONUS)

  // Held-out data (LPPD only, not in likelihood)
  int<lower=0> N_test;
  int<lower=0> G_test;
  array[N_test] real q_test;
  array[N_test] int<lower=1, upper=G_test> gauge_test_idx;
  array[G_test] int<lower=0, upper=R> region_of_test_gauge;   // 0 = LORO held-out region
  array[G_test] real c_test;
}

parameters {
  // Structural per-station hyperparameters (global)
  real alpha_mu;
  real beta_mu;
  real<lower=0> tau_mu;

  // Region-level hyperparameters for sigma and xi (retained from baseline)
  vector[R] log_sigma_r_raw;
  vector[R] xi_r_raw;
  vector<lower=0>[R] sigma_lsigma_r;
  vector<lower=0>[R] sigma_xi_r;

  // Per-gauge non-centered deviations (training only)
  vector[G_train] mu_i_z;
  vector[G_train] log_sigma_i_z;
  vector[G_train] xi_i_z;
}

transformed parameters {
  vector[R] log_sigma_r = -0.7 + 0.5 * log_sigma_r_raw;
  vector[R] xi_r = 0.3 * xi_r_raw;

  vector[G_train] mu_i;
  vector[G_train] log_sigma_i;
  vector[G_train] xi_i;

  for (g in 1:G_train) {
    int r = region_of_train_gauge[g];
    mu_i[g] = alpha_mu + beta_mu * c_train[g] + tau_mu * mu_i_z[g];
    log_sigma_i[g] = log_sigma_r[r] + sigma_lsigma_r[r] * log_sigma_i_z[g];
    xi_i[g] = xi_r[r] + sigma_xi_r[r] * xi_i_z[g];
  }
}

model {
  // Structural hyperpriors (null-favored)
  alpha_mu ~ normal(1.0, 0.5);
  beta_mu ~ normal(0, 0.5);
  tau_mu ~ normal(0, 0.3) T[0, ];

  // Region-level priors
  log_sigma_r_raw ~ std_normal();
  xi_r_raw ~ std_normal();
  sigma_lsigma_r ~ cauchy(0, 1);
  sigma_xi_r ~ cauchy(0, 1);

  // Per-gauge non-centered
  mu_i_z ~ std_normal();
  log_sigma_i_z ~ std_normal();
  xi_i_z ~ std_normal();

  // Likelihood: training only
  for (n in 1:N_train) {
    int g = gauge_train_idx[n];
    target += gev_lpdf(q_train[n] | mu_i[g], exp(log_sigma_i[g]), xi_i[g]);
  }
}

generated quantities {
  // Posterior-predictive log-likelihood per held-out AMS row.
  // One Monte Carlo draw per posterior sample (per (gauge, posterior_draw) pair).
  vector[N_test] log_lik_test;
  if (N_test > 0) {
    // Cache per-gauge draws
    vector[G_test] mu_test_draw;
    vector[G_test] log_sigma_test_draw;
    vector[G_test] xi_test_draw;

    for (g in 1:G_test) {
      int r_t = region_of_test_gauge[g];

      // Structural mu_test
      mu_test_draw[g] = alpha_mu + beta_mu * c_test[g] + tau_mu * normal_rng(0, 1);

      // log_sigma_test
      real lsigma_r_t;
      real sd_lsigma_r_t;
      if (r_t > 0) {
        lsigma_r_t = log_sigma_r[r_t];
        sd_lsigma_r_t = sigma_lsigma_r[r_t];
      } else {
        // LORO held-out region: draw from across-region prior (fixed hyperprior)
        lsigma_r_t = -0.7 + 0.5 * normal_rng(0, 1);
        sd_lsigma_r_t = abs(cauchy_rng(0, 1));
        if (sd_lsigma_r_t > 5) sd_lsigma_r_t = 5;     // cap heavy tail
      }
      log_sigma_test_draw[g] = lsigma_r_t + sd_lsigma_r_t * normal_rng(0, 1);

      // xi_test
      real xi_r_t;
      real sd_xi_r_t;
      if (r_t > 0) {
        xi_r_t = xi_r[r_t];
        sd_xi_r_t = sigma_xi_r[r_t];
      } else {
        xi_r_t = 0.3 * normal_rng(0, 1);
        sd_xi_r_t = abs(cauchy_rng(0, 1));
        if (sd_xi_r_t > 5) sd_xi_r_t = 5;
      }
      xi_test_draw[g] = xi_r_t + sd_xi_r_t * normal_rng(0, 1);
    }

    // Per-AMS log-likelihood
    for (n in 1:N_test) {
      int g_t = gauge_test_idx[n];
      log_lik_test[n] = gev_lpdf(
        q_test[n] | mu_test_draw[g_t], exp(log_sigma_test_draw[g_t]), xi_test_draw[g_t]
      );
    }
  }
}
