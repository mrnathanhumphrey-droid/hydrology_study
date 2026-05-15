// Baseline Renard 2011-form with held-out test data for LPPD comparison.
//
// Identical to baseline_gev_partial_pool.stan in fit math:
//   q_ij ~ GEV(mu_i, sigma_i, xi_i)
//   mu_i ~ Normal(mu_r, sigma_mu_r)            // per-region partial pool on mu
//   log_sigma_i ~ Normal(log_sigma_r, sigma_lsigma_r)
//   xi_i ~ Normal(xi_r, sigma_xi_r)
//
// Adds held-out test data in data block + log_lik_test in generated quantities.
// For LORO test catchments (region_of_test_gauge=0), held-out region params drawn from fixed prior.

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
  int<lower=1> N_train;
  int<lower=1> G_train;
  int<lower=1> R;
  array[N_train] real q_train;
  array[N_train] int<lower=1, upper=G_train> gauge_train_idx;
  array[G_train] int<lower=1, upper=R> region_of_train_gauge;

  int<lower=0> N_test;
  int<lower=0> G_test;
  array[N_test] real q_test;
  array[N_test] int<lower=1, upper=G_test> gauge_test_idx;
  array[G_test] int<lower=0, upper=R> region_of_test_gauge;
}

parameters {
  vector[R] mu_r_raw;
  vector[R] log_sigma_r_raw;
  vector[R] xi_r_raw;
  vector<lower=0>[R] sigma_mu_r;
  vector<lower=0>[R] sigma_lsigma_r;
  vector<lower=0>[R] sigma_xi_r;
  vector[G_train] mu_i_z;
  vector[G_train] log_sigma_i_z;
  vector[G_train] xi_i_z;
}

transformed parameters {
  vector[R] mu_r = 1.0 + 0.5 * mu_r_raw;
  vector[R] log_sigma_r = -0.7 + 0.5 * log_sigma_r_raw;
  vector[R] xi_r = 0.3 * xi_r_raw;

  vector[G_train] mu_i;
  vector[G_train] log_sigma_i;
  vector[G_train] xi_i;
  for (g in 1:G_train) {
    int r = region_of_train_gauge[g];
    mu_i[g] = mu_r[r] + sigma_mu_r[r] * mu_i_z[g];
    log_sigma_i[g] = log_sigma_r[r] + sigma_lsigma_r[r] * log_sigma_i_z[g];
    xi_i[g] = xi_r[r] + sigma_xi_r[r] * xi_i_z[g];
  }
}

model {
  mu_r_raw ~ std_normal();
  log_sigma_r_raw ~ std_normal();
  xi_r_raw ~ std_normal();
  sigma_mu_r ~ cauchy(0, 1);
  sigma_lsigma_r ~ cauchy(0, 1);
  sigma_xi_r ~ cauchy(0, 1);
  mu_i_z ~ std_normal();
  log_sigma_i_z ~ std_normal();
  xi_i_z ~ std_normal();

  for (n in 1:N_train) {
    int g = gauge_train_idx[n];
    target += gev_lpdf(q_train[n] | mu_i[g], exp(log_sigma_i[g]), xi_i[g]);
  }
}

generated quantities {
  vector[N_test] log_lik_test;
  if (N_test > 0) {
    vector[G_test] mu_test_draw;
    vector[G_test] log_sigma_test_draw;
    vector[G_test] xi_test_draw;

    for (g in 1:G_test) {
      int r_t = region_of_test_gauge[g];

      real mu_r_t;
      real sd_mu_r_t;
      real lsigma_r_t;
      real sd_lsigma_r_t;
      real xi_r_t;
      real sd_xi_r_t;

      if (r_t > 0) {
        mu_r_t = mu_r[r_t];
        sd_mu_r_t = sigma_mu_r[r_t];
        lsigma_r_t = log_sigma_r[r_t];
        sd_lsigma_r_t = sigma_lsigma_r[r_t];
        xi_r_t = xi_r[r_t];
        sd_xi_r_t = sigma_xi_r[r_t];
      } else {
        // LORO held-out region: fixed across-region prior
        mu_r_t = 1.0 + 0.5 * normal_rng(0, 1);
        sd_mu_r_t = abs(cauchy_rng(0, 1));
        if (sd_mu_r_t > 5) sd_mu_r_t = 5;
        lsigma_r_t = -0.7 + 0.5 * normal_rng(0, 1);
        sd_lsigma_r_t = abs(cauchy_rng(0, 1));
        if (sd_lsigma_r_t > 5) sd_lsigma_r_t = 5;
        xi_r_t = 0.3 * normal_rng(0, 1);
        sd_xi_r_t = abs(cauchy_rng(0, 1));
        if (sd_xi_r_t > 5) sd_xi_r_t = 5;
      }
      mu_test_draw[g] = mu_r_t + sd_mu_r_t * normal_rng(0, 1);
      log_sigma_test_draw[g] = lsigma_r_t + sd_lsigma_r_t * normal_rng(0, 1);
      xi_test_draw[g] = xi_r_t + sd_xi_r_t * normal_rng(0, 1);
    }

    for (n in 1:N_test) {
      int g_t = gauge_test_idx[n];
      log_lik_test[n] = gev_lpdf(
        q_test[n] | mu_test_draw[g_t], exp(log_sigma_test_draw[g_t]), xi_test_draw[g_t]
      );
    }
  }
}
