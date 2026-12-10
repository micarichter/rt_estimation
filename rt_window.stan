// stan version of Rt estimation 
// last edited 12.3.2026

// # Functions
functions {
  vector logSEIR(real t,                 // time
                vector y,                // state
                array[] real parms) {    // parameters
    real beta = parms[1];
    real delta = parms[2];
    real gamma = parms[3];
    vector[3] dydt;
    dydt[1] = -beta * exp(y[3]); // logS
    dydt[2] = beta * exp(y[1] + y[3] - y[2]) - delta; // logE
    dydt[3] = delta * exp(y[2] - y[3]) - gamma; // logI
    return dydt;
  }
}

// # Data Module
data {
  int<lower=0> n_sens; // total number of human sensors 
  real t0; // start of epidemic
  array[n_sens] real<lower=0> Etime; // times of exposure
  array[n_sens] real<lower=0> Itime; // times of infection
  array[n_sens] real<lower=0> Rtime; // times of recovery
  array[n_sens] int<lower=0, upper=1> Estat; // t1 event indicator (1 if observed, 0 if censored)
  array[n_sens] int<lower=0, upper=1> Istat; // t2 event indicator (1 if observed, 0 if censored)
  array[n_sens] int<lower=0, upper=1> Rstat; // t3 event indicator (1 if observed, 0 if censored)
  array[n_sens] int<lower=0, upper=1> Erisk; 
  array[n_sens] int<lower=0, upper=1> Irisk;
  array[n_sens] int<lower=0, upper=1> Rrisk;
  
  int<lower=1> ltimes;
  array[ltimes] real times; 
  array[n_sens] int<lower=1> Etime_idx;

  // natural history totals, pooled over [nh_start, window end] (computed in R)
  // used for delta (E -> I) and gamma (I -> R), assumed constant over time
  real<lower=0> infected;   // E -> I transitions observed
  real<lower=0> time_in_E;  // total person-time in E
  real<lower=0> recovered;  // I -> R transitions observed
  real<lower=0> time_in_I;  // total person-time in I
}

// Transformed Data
transformed data {
  vector[4] alpha = [0.5, 0.5, 0.5, 0.5]'; // Jeffreys prior initialized

  // Initial state indicator counts
  int<lower=0> nS_init = 0; // (Erisk == 1) 
  int<lower=0> nE_init = 0; // (Erisk == 0) & (Irisk == 1)
  int<lower=0> nI_init = 0; // (Irisk == 0) & (Rrisk == 1)
  int<lower=0> nR_init = 0; // (Rrisk == 0) & (Rstat == 1)
  
  for (i in 1:n_sens) {
    // Initial state counts
    if (Erisk[i] == 1) {
      nS_init += 1;
    }
    
    if (Erisk[i] == 0 && Irisk[i] == 1) {
      nE_init += 1;
    }
    if (Irisk[i] == 0 && Rrisk[i] == 1) {
      nI_init += 1;
    }
    if (Rrisk[i] == 0 && Rstat[i] == 1) {
      nR_init += 1;
    }
  }
}


// # Parameter Module
parameters {
  real <lower=-3, upper=3> lnbeta;
  real <lower=-3, upper=1> lndelta; // upper = 1
  real <lower=-3, upper=1> lngamma; // upper = 1
  simplex[4] rho;
}

transformed parameters {
  real beta = exp(lnbeta);
  real delta = exp(lndelta);
  real gamma = exp(lngamma);
  
  real rhoS = rho[1];
  real rhoE = rho[2];
  real rhoI = rho[3];
  real rhoR = rho[4];
 
  vector[3] init; // to avoid log(0)
  init[1] = log(fmax(rhoS, 1e-12));
  init[2] = log(fmax(rhoE, 1e-12));
  init[3] = log(fmax(rhoI, 1e-12));
  
  array[3] real parms;  // parameters 
  parms[1] = beta;
  parms[2] = delta;
  parms[3] = gamma;
  
}

// # Model Defining Module
model {
  // Likelihood function
  // solve ODE to get logS and logI
  // lnbeta ~ normal(0, 3);
  // lndelta ~ normal(0, 3);
  // lngamma ~ normal(-1.95, 3);
  
  array[ltimes] vector[3] temp = ode_rk45(logSEIR, init, t0, times, parms);
  
  for (i in 1:n_sens) {
    int idx = Etime_idx[i];
    // from E
    if (Erisk[i] == 1) {
      target += temp[idx, 1]; // logS(Etime[Erisk==1])
    }
    if (Erisk[i] == 1 && Estat[i] == 1) {
      target += lnbeta + temp[idx, 3]; // lnbeta + logI(Etime[exposed])
    }
  }
 if (nE_init > 0) {
    target += nE_init * log(rhoE); // initially exposed
  }
  // from I, 0.5 is small sample correction
  target += lndelta * (infected + 0.5) - exp(lndelta) * time_in_E;
  if (nI_init > 0) {
    target += nI_init * log(rhoI); // initially infected
  }
  // from R, 0.5 is small sample correction
  target += lngamma * (recovered + 0.5) - exp(lngamma) * time_in_I;
  if (nR_init > 0) {
    target += nR_init * log(rhoR); // initially recovered
  }

  // Jeffreys prior on initial state proportions.
  // The empirical counts already enter via the likelihood above
  // (logS(Etime) for S; nE/nI/nR_init * log(rho) for E, I, R),
  // so they are not repeated here.
  target += dirichlet_lpdf(rho | alpha);   // alpha = 0.5
}

// # Generated quantities  
generated quantities {
  array[ltimes] vector[3] state;
  real Rt_end;
  real S_end;
  
  state = ode_rk45(logSEIR, init, t0, times, parms);
  
  S_end = exp(state[ltimes, 1]);
  Rt_end = exp(lnbeta - lngamma + state[ltimes, 1]);
}

