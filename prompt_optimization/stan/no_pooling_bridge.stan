// No-pooling SIS model for the prompt-optimisation search, written for bridge sampling.
// Same parameters, bounds, mean and variance formulas as
// ../no_pooling_LLM_informed_priors_popadj/no_pooling_LLM_informed_priors_monthly.stan, with:
//  * data = transitions (one row per observation whose previous round is observed, plus each
//    district's first observation, which starts from the latent P0);
//  * the Beta priors given as an equal MIXTURE of K prior sets (K = 1 is the ordinary case);
//  * every term added with target += and a full _lpdf (never ~), so that all normalising
//    constants are in the log density, as bridge sampling needs;
//  * no generated quantities (predictions are made in R from the draws).

data {
  int<lower=1> N;                               // transitions
  int<lower=1> D;                               // districts
  array[N] int<lower=1, upper=D> district_id;
  vector[N] y;                                  // observed value
  vector[N] y_prev;                             // previous observed value (0 where from_P0)
  array[N] int<lower=0, upper=1> from_P0;       // 1: the previous value is the latent P0
  vector<lower=0>[D] pop;                       // fixed reference under-5 population
  real P0_meanlog;
  real<lower=0> P0_sdlog;

  int<lower=1> K;                               // number of prior sets in the mixture
  array[K] vector<lower=1e-6>[D] a_p;
  array[K] vector<lower=1e-6>[D] b_p;
  array[K] vector<lower=1e-6>[D] a_gamma;
  array[K] vector<lower=1e-6>[D] b_gamma;
  array[K] vector<lower=1e-6>[D] a_omega;
  array[K] vector<lower=1e-6>[D] b_omega;
}

parameters {
  array[D] real<lower=1e-10, upper=1-1e-10> p;       // monthly exit probability
  array[D] real<lower=1e-10, upper=1-1e-10> gamma;   // monthly incidence rate (fraction of U5 pop)
  array[D] real<lower=1e-10, upper=1-1e-10> omega;   // SD of monthly arrivals (fraction of U5 pop)
  array[D] real<lower=1e-10> P0;                     // latent starting value (count scale)
}

transformed parameters {
  array[D] real beta1;
  array[D] real beta0;
  array[D] real c1;
  array[D] real c0_arrival_bernoulli;
  array[D] real sum_pi_sq;

  for (d in 1:D) {
    real q            = 1 - p[d];
    real gamma_count  = gamma[d] * pop[d];

    beta1[d] = pow(q, 6);
    c1[d]    = beta1[d] * (1 - beta1[d]);

    real sum_pi_s           = 0;
    real sum_pi_s_one_minus = 0;
    real sum_pi_s_sq_local  = 0;
    for (s in 1:6) {
      real pi_s = pow(q, 6 - s);
      sum_pi_s           += pi_s;
      sum_pi_s_one_minus += pi_s * (1 - pi_s);
      sum_pi_s_sq_local  += pi_s * pi_s;
    }
    beta0[d]                = gamma_count * sum_pi_s;
    c0_arrival_bernoulli[d] = gamma_count * sum_pi_s_one_minus;
    sum_pi_sq[d]            = sum_pi_s_sq_local;
  }
}

model {
  // District-specific priors (no pooling): equal mixture of the K prior sets
  for (d in 1:D) {
    vector[K] lp;
    for (k in 1:K) {
      lp[k] = beta_lpdf(p[d]     | a_p[k, d],     b_p[k, d])
            + beta_lpdf(gamma[d] | a_gamma[k, d], b_gamma[k, d])
            + beta_lpdf(omega[d] | a_omega[k, d], b_omega[k, d]);
    }
    target += log_sum_exp(lp) - log(K);
    target += lognormal_lpdf(P0[d] | P0_meanlog, P0_sdlog);
  }

  // Likelihood: variance derived from the SIS process (affine in the previous value)
  for (n in 1:N) {
    int d = district_id[n];
    real P_prev = from_P0[n] == 1 ? P0[d] : y_prev[n];
    real omega_count   = omega[d] * pop[d];
    real variance_term = c1[d] * P_prev
                       + c0_arrival_bernoulli[d]
                       + omega_count^2 * sum_pi_sq[d];
    target += normal_lpdf(y[n] | beta0[d] + beta1[d] * P_prev, sqrt(variance_term));
  }
}
