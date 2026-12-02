// model_checkpoint_uni_wy.stan -- the checkpoint benchmark: the share of the
// run passed by each issue week, one normal across years per week.
//
//   q[y,d]    ~ normal(mu[d], tau[d])            the year's true logit share
//   ybar[y,d] ~ normal(q[y,d], sd_up[y,d])       its BT-SPAS-X x PLAD estimate
//   so  ybar[y,d] ~ normal(mu[d], sqrt(tau[d]^2 + sd_up[y,d]^2))
//
// The historical share passed by week C_d, with BT-SPAS-X's uncertainty
// carried as known measurement sd. It uses no weeks of the year being
// forecast, so it does not update in season: it is the forecast a timing model
// has to beat at the quantity runSRJPE's JPE.stan reads. Each issue week is
// modelled on its own, so a draw's shares need not rise from one week to the
// next; it is scored one week at a time. In the hand-off ybar, sd_up and cens
// are the median, sd and censoring of each season's paired draws of the logit
// share (checkpoint_draw_stats() in scripts/03_inseason/jpe_handoff.R); a
// season without paired draws, and the moment-based scorers, take them from
// the weekly moments (scripts/01_data_prep/prop_checkpoint_moment.R). A year
// whose share is at the floor or ceiling (cens) enters as censored: only that
// its estimate lies beyond the bound.
//
// PRIORS. Centres follow from the trapping window, model weeks 10 to 40: a run
// spread evenly over its 31 weeks has passed (C_d - 9) / 31 by the end of week
// C_d. Scales are wide on the share scale so the record sets the answer.
data {
  int<lower=1> D;                              // number of issue weeks
  array[D] int<lower=10, upper=40> ckpt_wk;    // their model weeks
  int<lower=1> Nyrs;
  array[Nyrs] vector[D] ybar;                  // per year and week, logit share passed
  array[Nyrs] vector<lower=0>[D] sd_up;        // its measurement sd
  array[Nyrs, D] int<lower=-1, upper=1> cens;    // -1 below the floor, +1 above the ceiling, 0 measured
  real<upper=0> bound;                         // the floor, logit(eps); the ceiling is -bound

  int<lower=0, upper=1> use_cov;
  int<lower=0> NS_bCov;                              // non-reference water-year levels; 0 if use_cov = 0
  array[Nyrs] int<lower=0, upper=NS_bCov> wy_index;  // 0 = reference level
  int<lower=0, upper=NS_bCov> wy_index_new;
}

transformed data {
  // the even run's share passed by each issue week, on the logit
  vector[D] mu0;
  for (d in 1:D) mu0[d] = logit((ckpt_wk[d] - 9) / 31.0);
}

parameters {
  vector[D] mu;                                             // typical logit share, per week
  matrix[use_cov ? D : 0, use_cov ? NS_bCov : 0] beta_wy;
  vector<lower=0>[D] tau;                                   // between-year sd, per week
}

model {
  // mu[d] is the typical logit share passed by week C_d, centred on the even
  // run (32%, 48%, 61% and 74% at weeks 19, 24, 28 and 32). Two sd span 0.019
  // to 0.98 about a centre of 0.5, so the record, not the centre, sets it:
  // with 16 or more training years the prior pulls the fitted mean by under
  // a tenth.
  mu ~ normal(mu0, 2);
  // tau[d] is the between-year sd of that logit share. Median 0.67, 95% below
  // 1.96: at a share of one half, one sd moves it to 0.27-0.73 at tau = 1 and
  // to 0.12-0.88 at tau = 1.96. Beyond about 3 a mid-run share is spread over
  // nearly all of (0, 1), so a heavier tail adds nothing the share can show.
  tau ~ normal(0, 1);
  // water-year effects on the same scale as tau; off in the benchmark
  if (use_cov) to_vector(beta_wy) ~ normal(0, 1);

  for (iyr in 1:Nyrs) {
    vector[D] m = mu;
    if (use_cov && wy_index[iyr] > 0) m += beta_wy[, wy_index[iyr]];
    for (d in 1:D) {
      if (cens[iyr, d] == 0)
        ybar[iyr, d] ~ normal(m[d], sqrt(square(tau[d]) + square(sd_up[iyr, d])));
      else if (cens[iyr, d] < 0)
        target += normal_lcdf(bound | m[d], sqrt(square(tau[d]) + square(sd_up[iyr, d])));
      else
        target += normal_lcdf(bound | -m[d], sqrt(square(tau[d]) + square(sd_up[iyr, d])));  // = lccdf(-bound), which underflows past z of 8
    }
  }
}

generated quantities {
  // a new year's share passed by each issue week
  vector[D] eta_new;
  {
    vector[D] m = mu;
    if (use_cov && wy_index_new > 0) m += beta_wy[, wy_index_new];
    for (d in 1:D) eta_new[d] = normal_rng(m[d], tau[d]);
  }
  vector[D] prop_forecast = inv_logit(eta_new);
  // top-level priors only, for power-scaling
  real lprior = normal_lpdf(mu | mu0, 2) + normal_lpdf(tau | 0, 1);
}
