functions {
  // One deterministic trajectory is used by both likelihood and predictions.
  matrix rsv_trajectory(int T_burn, int T_obs, int A, array[,] real phi_matrix,
      vector N_eval, vector weekly_births, vector weekly_deaths, array[,] int V,
      real beta_mean, real beta_amp, real t_peak, vector IHR_a, vector OAR_a,
      real gamma, real gamma_H, real sigma, real eta, real r_P,
      real k_U_I, real k_U_H, real omega_U_I, real omega_U_H,
      array[,] real K_U, real K_s, array[] int tau_V, vector VE_s, vector VE_o, vector VE_h, real omega_V,
      real K_P_I, real K_P_H, real omega_P,
      vector S_init, vector E_init, vector I_init, vector H_init, vector R_init,
      vector M_U_I_init, vector M_U_H_init) {
    int T = T_burn + T_obs;
    matrix[T, 9 * A] trajectory = rep_matrix(0, T, 9 * A);
    matrix[8, A] X = rep_matrix(0, 8, A);
    vector[A] M_I = M_U_I_init;
    vector[A] M_H = M_U_H_init;
    real M_P = 0.5;
    vector[A] alpha = [1.0 / 52, 1.0 / 208, 1.0 / 780, 1.0 / 2340, 0]';
    X[1] = to_row_vector(S_init);
    X[3] = to_row_vector(E_init);
    X[5] = to_row_vector(I_init);
    X[7] = to_row_vector(H_init);
    X[8] = to_row_vector(R_init);
    for (a in 1:A) {
      real n = sum(X[, a]);
      trajectory[1, 2*A+a] = n;
      trajectory[1, 4*A+a] = (X[1,a]+X[2,a]) / n;
      trajectory[1, 5*A+a] = (X[3,a]+X[4,a]) / n;
      trajectory[1, 6*A+a] = (X[5,a]+X[6,a]) / n;
      trajectory[1, 7*A+a] = X[7,a] / n;
      trajectory[1, 8*A+a] = X[8,a] / n;
    }
    for (t in 2:T) {
      matrix[8, A] aging = rep_matrix(0, 8, A);
      matrix[8, A] X_next = X;
      vector[A] N;
      vector[A] infectious;
      vector[A] M_I_next;
      vector[A] M_H_next;
      vector[A] p_out;
      real births = weekly_births[t];
      real beta_t = beta_mean * (1 + beta_amp * cos(2*pi()/52 * ((t-1)%52+1-t_peak)));
      real M_P_next;
      if (t == T_burn + 1) {
        // Anchor the evaluation-year population, retaining state proportions.
        for (a in 1:A) X[,a] *= N_eval[a] / sum(X[,a]);
      }
      for (a in 1:A) {
        N[a] = sum(X[,a]);
        infectious[a] = X[5,a] + X[6,a];
        if (N[a] <= 0) reject("Nonpositive age-specific population");
      }
      for (a in 1:4) p_out[a] = 1 - exp(-alpha[a]);
      p_out[5] = 1 - exp(-weekly_deaths[t] / N[5]);
      M_P_next = M_P + births/N[1]*r_P*M_I[4] - omega_P*M_P - alpha[1]*M_P;
      for (a in 1:A) {
        vector[8] inflow = rep_vector(0, 8);
        real mi = M_I[a]*K_U[a,1] + (a == 1 ? K_P_I*M_P : 0);
        real mh = M_H[a]*K_U[a,2] + (a == 1 ? K_P_H*M_P : 0);
        real lambda = 0;
        int dose_t = t - tau_V[a];
        real scheduled = dose_t >= 1 ? V[dose_t,a] : 0;
        real su;
        real sv;
        real entered;
        real se_u;
        real se_v;
        real ei_u;
        real ei_v;
        real hu = IHR_a[a]/(1-IHR_a[a])*gamma/(1+mh);
        real hv = hu*(1-VE_h[a]);
        real leave_u = X[5,a]*(1-exp(-(gamma+hu)));
        real leave_v = X[6,a]*(1-exp(-(gamma+hv)));
        real ih_u = leave_u*hu/(gamma+hu);
        real ih_v = leave_v*hv/(gamma+hv);
        real hr = X[7,a]*(1-exp(-gamma_H));
        real rs = X[8,a]*(1-exp(-eta));
        real recovered = leave_u + leave_v - ih_u - ih_v + hr;
        real wane_v;
        if (a == 1) inflow[1] = births;
        else inflow = aging[,a-1];
        for (i in 1:A) lambda += beta_t*phi_matrix[a,i]*infectious[i]/(N[i]*(1+mi));
        aging[1,a] = X[1,a]*p_out[a];
        aging[2,a] = X[2,a]*p_out[a];
        su = X[1,a] + inflow[1] - aging[1,a];
        sv = X[2,a] + inflow[2] - aging[2,a];
        entered = fmin(scheduled, fmax(su, 0));
        su -= entered;
        sv += entered;
        se_u = su*(1-exp(-lambda));
        se_v = sv*(1-exp(-lambda*(1-VE_s[a])));
        wane_v = (sv - se_v)*(1-exp(-omega_V));
        ei_u = X[3,a]*(1-exp(-sigma));
        ei_v = X[4,a]*(1-exp(-sigma));
        aging[3,a] = (X[3,a]-ei_u)*p_out[a];
        aging[4,a] = (X[4,a]-ei_v)*p_out[a];
        aging[5,a] = (X[5,a]-leave_u)*p_out[a];
        aging[6,a] = (X[6,a]-leave_v)*p_out[a];
        aging[7,a] = (X[7,a]-hr)*p_out[a];
        aging[8,a] = (X[8,a]-rs)*p_out[a];
        X_next[1,a] = su-se_u+rs+wane_v;
        X_next[2,a] = sv-se_v-wane_v;
        X_next[3,a] = X[3,a]+se_u-ei_u+inflow[3]-aging[3,a];
        X_next[4,a] = X[4,a]+se_v-ei_v+inflow[4]-aging[4,a];
        X_next[5,a] = X[5,a]+ei_u-leave_u+inflow[5]-aging[5,a];
        X_next[6,a] = X[6,a]+ei_v-leave_v+inflow[6]-aging[6,a];
        X_next[7,a] = X[7,a]+ih_u+ih_v-hr+inflow[7]-aging[7,a];
        X_next[8,a] = X[8,a]+recovered-rs+inflow[8]-aging[8,a];
        M_I_next[a] = M_I[a]+k_U_I*recovered/(N[a]*(1+K_s*M_I[a]))-omega_U_I*M_I[a];
        M_H_next[a] = M_H[a]+k_U_H*recovered/(N[a]*(1+K_s*M_H[a]))-omega_U_H*M_H[a];
        trajectory[t,a] = ih_u+ih_v;
        trajectory[t,A+a] = (ei_u + ei_v*(1-VE_o[a]))*OAR_a[a];
        trajectory[t,2*A+a] = sum(X_next[,a]);
        trajectory[t,3*A+a] = entered;
        trajectory[t,4*A+a] = (X_next[1,a]+X_next[2,a])/sum(X_next[,a]);
        trajectory[t,5*A+a] = (X_next[3,a]+X_next[4,a])/sum(X_next[,a]);
        trajectory[t,6*A+a] = (X_next[5,a]+X_next[6,a])/sum(X_next[,a]);
        trajectory[t,7*A+a] = X_next[7,a]/sum(X_next[,a]);
        trajectory[t,8*A+a] = X_next[8,a]/sum(X_next[,a]);
      }
      X = X_next; M_I = M_I_next; M_H = M_H_next; M_P = M_P_next;
    }
    return trajectory;
  }
}
data {
  int<lower=1> T_obs;
  int<lower=1> T_burn;
  int<lower=5,upper=5> A;
  array[A,A] real<lower=0> phi_matrix;
  vector<lower=0>[A] N;
  vector<lower=1>[A] N_eval;
  vector<lower=0>[T_burn+T_obs] weekly_births;
  vector<lower=0>[T_burn+T_obs] weekly_deaths;
  array[T_obs,A] int<lower=0> obs_hosp;
  array[T_obs,A] int<lower=0> obs_out;
  array[T_burn+T_obs,A] int<lower=0> V;
  real<lower=0> gamma;
  real<lower=0> gamma_H;
  real<lower=0> sigma;
  real<lower=0> eta;
  real<lower=0> r_P;
  real<lower=0> k_U_I;
  real<lower=0> k_U_H;
  real<lower=0> omega_U_I;
  real<lower=0> omega_U_H;
  array[A,2] real<lower=0> K_U;
  real<lower=0> K_s;
  array[A] int<lower=0> tau_V;
  vector<lower=0,upper=1>[A] VE_s;
  vector<lower=0,upper=1>[A] VE_o;
  vector<lower=0,upper=1>[A] VE_h;
  real<lower=0> omega_V;
  real<lower=0> K_P_I;
  real<lower=0> K_P_H;
  real<lower=0> omega_P;
  vector<lower=0>[A] IHR_alpha;
  vector<lower=0>[A] IHR_beta;
  vector<lower=0>[A] OAR_alpha;
  vector<lower=0>[A] OAR_beta;
  vector<lower=0>[A] rho_in_alpha;
  vector<lower=0>[A] rho_in_beta;
  vector<lower=0>[A] rho_out_alpha;
  vector<lower=0>[A] rho_out_beta;
  vector<lower=0>[A] I_init;
  vector<lower=0>[A] E_init;
  vector<lower=0>[A] H_init;
  vector<lower=0>[A] R_init;
  vector<lower=0>[A] S_init;
  vector<lower=0>[A] M_U_I_init;
  vector<lower=0>[A] M_U_H_init;
}
parameters {
  real<lower=0.02,upper=0.10> beta_mean;
  real<lower=0.1,upper=0.4> beta_amp;
  real<lower=38,upper=50> t_peak;
  vector<lower=1e-5,upper=0.9999>[A] IHR_a;
  vector<lower=1e-5,upper=0.9999>[A] OAR_a;
  vector<lower=1e-5,upper=0.9999>[A] rho_in;
  vector<lower=1e-5,upper=0.9999>[A] rho_out;
  real<lower=0.05> phi_in;
  real<lower=0.05> phi_out;
}
transformed parameters {
  matrix[T_obs,A] mu_hosp;
  matrix[T_obs,A] mu_out;
  {
    matrix[T_burn+T_obs,9*A] traj = rsv_trajectory(T_burn,T_obs,A,phi_matrix,N_eval,
      weekly_births,weekly_deaths,V,beta_mean,beta_amp,t_peak,IHR_a,OAR_a,
      gamma,gamma_H,sigma,eta,r_P,k_U_I,k_U_H,omega_U_I,omega_U_H,K_U,K_s,tau_V,
      VE_s,VE_o,VE_h,omega_V,K_P_I,K_P_H,omega_P,S_init,E_init,I_init,H_init,R_init,M_U_I_init,M_U_H_init);
    for (w in 1:T_obs) for (a in 1:A) {
      mu_hosp[w,a] = fmax(1e-6,traj[T_burn+w,a]*rho_in[a]);
      mu_out[w,a] = fmax(1e-6,traj[T_burn+w,A+a]*rho_out[a]);
    }
  }
}
model {
  beta_mean ~ normal(0.04,0.008);
  beta_amp ~ beta(7,13);
  t_peak ~ normal(40,1.5);
  IHR_a ~ beta(IHR_alpha,IHR_beta);
  OAR_a ~ beta(OAR_alpha,OAR_beta);
  rho_in ~ beta(rho_in_alpha,rho_in_beta);
  rho_out ~ beta(rho_out_alpha,rho_out_beta);
  phi_in ~ normal(4,2);
  phi_out ~ normal(4,2);
  for (w in 1:T_obs) for (a in 1:A) {
    obs_hosp[w,a] ~ neg_binomial_2(mu_hosp[w,a],phi_in);
    obs_out[w,a] ~ neg_binomial_2(mu_out[w,a],phi_out);
  }
}
generated quantities {
  matrix[T_obs,A] exp_inc_H;
  matrix[T_obs,A] exp_inc_O;
  array[T_obs,A] int<lower=0> pred_obs_hosp;
  array[T_obs,A] int<lower=0> pred_obs_out;
  vector[A] N_final;
  matrix[T_burn+T_obs,A] S_trace;
  matrix[T_burn+T_obs,A] E_trace;
  matrix[T_burn+T_obs,A] I_trace;
  matrix[T_burn+T_obs,A] H_trace;
  matrix[T_burn+T_obs,A] R_trace;
  {
    matrix[T_burn+T_obs,9*A] traj = rsv_trajectory(T_burn,T_obs,A,phi_matrix,N_eval,
      weekly_births,weekly_deaths,V,beta_mean,beta_amp,t_peak,IHR_a,OAR_a,
      gamma,gamma_H,sigma,eta,r_P,k_U_I,k_U_H,omega_U_I,omega_U_H,K_U,K_s,tau_V,
      VE_s,VE_o,VE_h,omega_V,K_P_I,K_P_H,omega_P,S_init,E_init,I_init,H_init,R_init,M_U_I_init,M_U_H_init);
    for (w in 1:T_obs) for (a in 1:A) {
      exp_inc_H[w,a] = traj[T_burn+w,a];
      exp_inc_O[w,a] = traj[T_burn+w,A+a];
      pred_obs_hosp[w,a] = neg_binomial_2_rng(mu_hosp[w,a],phi_in);
      pred_obs_out[w,a] = neg_binomial_2_rng(mu_out[w,a],phi_out);
    }
    for (a in 1:A) {
      N_final[a] = traj[T_burn+T_obs,2*A+a];
      for (t in 1:(T_burn+T_obs)) {
        S_trace[t,a] = traj[t,4*A+a];
        E_trace[t,a] = traj[t,5*A+a];
        I_trace[t,a] = traj[t,6*A+a];
        H_trace[t,a] = traj[t,7*A+a];
        R_trace[t,a] = traj[t,8*A+a];
      }
    }
  }
}
