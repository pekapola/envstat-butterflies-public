data {
    int<lower=0> N; // #samples
    int<lower=1> S; // #species
    int<lower=1> K; // #covariates

    array[N] int<lower=0> P_t; // Peak abundance of the current generation
    array[N] int<lower=0> P_t1; // Peak abundance of the previous generation
    array[N] int<lower=1,upper=S> sp; // Species->int categorical variable

    array[N] row_vector[K] X;
}

parameters {
    vector[S] alpha_sp; // intraspecific intercept

    array[S] vector[K] beta_sp; // intraspecific coefficients
    
    array[S] real<lower=0> lambda0; // immigration rate
}

transformed parameters {
    vector[N] theta; // Reproduction rate
    vector[N] lambda; // Expected value of Pt
    
    for (n in 1:N) {
        theta[n] = exp(alpha_sp[sp[n]] + X[n] * (beta_sp[sp[n]]));
        lambda[n] = lambda0[sp[n]] + P_t1[n] * theta[n];
    }
}

model {
    alpha_sp ~ normal(0, 1);

    for (s in 1:S) {
        beta_sp[s] ~ normal(0, 0.1);
        lambda0[s] ~ exponential(5); // P(lambda0 >= 1) = exp(-5) ≈ 0.0067
    }
    
    P_t ~ poisson(lambda);
}

generated quantities {
  array[N] int<lower=0> P_t_rep;
  array[N] real ll;
  
  for (n in 1:N) {
    P_t_rep[n] = poisson_rng(lambda[n]);
    ll[n] = poisson_lpmf(Pt | lambda[n]);
  }
  
}
