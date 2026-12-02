// JPE.stan
// The integrated JPE model (decided 2026-11-12): Josh Korman's original
// model (scripts/original_code/JPE.stan) with downstream survival removed.
// section 4 of scripts/forecast/forecast_functions.R fits it with cmdstanr.
//
// For each tributary the model averages two things on the log scale:
//   the stock-recruit prior on the season total, and
//   the abundance to date divided by the share of the run passed.
// Survival to the Delta is applied in R after the fit, draw by draw, by week
// (section 3 of scripts/forecast/forecast_functions.R).
//
// Changes from Josh's model:
//   1. Removed DS_surv_mu, DS_surv_sd, lt_DS_surv, DS_surv, JPE_trib, JPE.
//      lt_DS_surv had its own prior and touched nothing else in the model,
//      so removing it leaves the posterior for pred_lgNtot and lt_cp unchanged.
//      Survival to the Delta is applied in R after the fit, draw by draw,
//      by week (see section 3 of scripts/forecast/forecast_functions.R).
//   2. pred_lgNx written as pred_lgNtot + log_inv_logit(lt_cp).
//      Same math as log(exp(pred_lgNtot) * cp), just avoids the exp/log round trip.
//      Optional; Josh's line is correct as written.
// Everything else is as in Josh's file.

data {
  int Ntribs;
  int Nfor;
  array[Ntribs,Nfor] real obs_Nx_mu;  // mean of log cumulative abundance through each forecast week
  array[Ntribs,Nfor] real obs_Nx_sd;  // sd of log cumulative abundance
  vector[Ntribs] srNtot_mu;           // log mean abundance from SR model (prior)
  vector[Ntribs] srNtot_sd;           // log sd of abundance
  array[Ntribs,Nfor] real cp_mu;      // logit cumulative proportion passed by forecast week (in-season model)
  array[Ntribs,Nfor] real cp_sd;      // sd of logit cumulative proportion
}

parameters {
  array[Ntribs,Nfor] real pred_lgNtot;  // log annual abundance
  array[Ntribs,Nfor] real lt_cp;        // logit cumulative proportion past trap by forecast week
}

transformed parameters {
  array[Ntribs,Nfor] real pred_lgNx;
  array[Ntribs,Nfor] real cp;

  for (itrib in 1:Ntribs) {
    for (ifor in 1:Nfor) {
      cp[itrib,ifor] = inv_logit(lt_cp[itrib,ifor]);
      pred_lgNx[itrib,ifor] = pred_lgNtot[itrib,ifor] + log_inv_logit(lt_cp[itrib,ifor]);
    }
  }
}

model {
  for (itrib in 1:Ntribs) {
    for (ifor in 1:Nfor) {
      obs_Nx_mu[itrib,ifor] ~ normal(pred_lgNx[itrib,ifor], obs_Nx_sd[itrib,ifor]);
      pred_lgNtot[itrib,ifor] ~ normal(srNtot_mu[itrib], srNtot_sd[itrib]);
      lt_cp[itrib,ifor] ~ normal(cp_mu[itrib,ifor], cp_sd[itrib,ifor]);
    }
  }
}

generated quantities {
  array[Ntribs,Nfor] real pred_Ntot;  // annual abundance at RST
  array[Nfor] real pred_Ntot_all;     // summed across tributaries at RST

  for (ifor in 1:Nfor) {
    for (itrib in 1:Ntribs) {
      pred_Ntot[itrib,ifor] = exp(pred_lgNtot[itrib,ifor]);
    }
    pred_Ntot_all[ifor] = sum(pred_Ntot[1:Ntribs,ifor]);
  }
  // Delta JPE (JPE_trib, JPE) now built in R from pred_Ntot and cp draws.
}
