data {
    int<lower=0> N; // #samples
    int<lower=1> K; // #covariates

    array[N] int<lower=0> P_t; // Peak abundance of the generation 2 (t)
    array[N] int<lower=0> P_t1; // Peak abundance of the generation 1 (t-1)
    array[N] int<lower=0> P_t2; // Peak abundance of the generation 0 (t-2)

    array[N] row_vector[K] X01; // Covariates between gens 0-1
    array[N] row_vector[K] X12; // Covariates between gens 1-2
}

parameters {
    real alpha; // intercept

    vector[K] beta; // coefficients
    
    real<lower=0> lambda0; // immigration rate
}

transformed parameters {
    vector[N] theta_t; // Reproduction rate of generation 2
    vector[N] theta_t1; // Reproduction rate of generation 1
    
    vector[N] lambda_t; // Expected value of Pt
    vector[N] lambda_t1; // Expected value of Pt1
    
    for (n in 1:N) {
        theta_t[n] = exp(alpha + X12[n] * beta);
        theta_t1[n] = exp(alpha + X01[n] * beta);
        
        lambda_t[n] = lambda0 + P_t1[n] * theta_t[n];
        lambda_t1[n] = lambda0 + P_t2[n] * theta_t1[n];
    }
}

model {
    alpha ~ normal(0, 1);

    beta ~ normal(0, 0.1);
    lambda0 ~ exponential(5); // P(lambda0 >= 1) = exp(-5) ≈ 0.0067
    
    P_t ~ poisson(lambda_t);
    P_t1 ~ poisson(lambda_t1);
}

generated quantities {
  array[N] int<lower=0> P_t_rep;
  array[N] int<lower=0> P_t1_rep;
  array[N] real ll_t;
  array[N] real ll_t1;
  
  for (n in 1:N) {
    P_t_rep[n] = poisson_rng(lambda_t[n]);
    P_t1_rep[n] = poisson_rng(lambda_t1[n]);
    
    ll_t[n] = poisson_lpmf(P_t | lambda_t[n]);
    ll_t1[n] = poisson_lpmf(P_t1 | lambda_t1[n]);
  }
  
}
