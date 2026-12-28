#include <R.h>
#include <math.h>

/* Length of Wt and Ft. Must equal M in the R scripts. */
  #define M_FIXED 1102
/* 1102 = 3 years x 365 days + 7 days */

  #define NPARMS (8 + 2 * M_FIXED)
  
  static double parms[NPARMS];

static double beta_I, beta_W, beta_F;
static double gamma_, omega_, b_, mu_;
static int    M;
static double *Wt, *Ft;

void initmod(void (* odeparms)(int *, double *))
{
  int N = NPARMS;
  odeparms(&N, parms);
  
  beta_I = parms[0];
  beta_W = parms[1];
  beta_F = parms[2];
  gamma_ = parms[3];
  omega_ = parms[4];
  b_     = parms[5];
  mu_    = parms[6];
  M      = (int)parms[7];  /* should equal M_FIXED */
    
    Wt = &parms[8];
  Ft = &parms[8 + M];
}

void sirwf_derivs (int *neq, double *t, double *y, double *ydot,
                   double *yout, int *ip)
{
  double S   = y[0];
  double Ihh = y[1];
  double Ihw = y[2];
  double Ihf = y[3];
  double Rr  = y[4];
  
  double u = *t;
  double Wt_interp, Ft_interp;
  
  if (u <= 0.0) {
    Wt_interp = Wt[0];
    Ft_interp = Ft[0];
  } else if (u >= (double)(M - 1)) {
    Wt_interp = Wt[M - 1];
    Ft_interp = Ft[M - 1];
  } else {
    int fl = (int)floor(u);
    int ce = fl + 1;
    double frac = u - (double)fl;
    
    Wt_interp = (Wt[ce] - Wt[fl]) * frac + Wt[fl];
    Ft_interp = (Ft[ce] - Ft[fl]) * frac + Ft[fl];
  }
  
  double I_sum = Ihh + Ihw + Ihf;
  
  ydot[0] = b_ - beta_I * S * I_sum - beta_W * S * Wt_interp
  - beta_F * S * Ft_interp - mu_ * S + omega_ * Rr;
  ydot[1] = beta_I * S * I_sum - gamma_ * Ihh - mu_ * Ihh;
  ydot[2] = beta_W * S * Wt_interp - gamma_ * Ihw - mu_ * Ihw;
  ydot[3] = beta_F * S * Ft_interp - gamma_ * Ihf - mu_ * Ihf;
  ydot[4] = gamma_ * I_sum - omega_ * Rr - mu_ * Rr;
}