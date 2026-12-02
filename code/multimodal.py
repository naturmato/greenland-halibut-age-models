# -*- coding: utf-8 -*-
"""
Created on Tue Jan 13 12:58:18 2026

@author: mato
"""

# Maximum likelihood with a L-BFGS-B optimization algorithm applying a Multimodal Gaussian model
# on Length-Frequency data for Greenland Halibut


import os
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.optimize import minimize
from scipy.special import softmax, expit
import warnings
warnings.filterwarnings("ignore")


# Length-frequency data
df_ghl = pd.read_csv("/data/df_ghl_lengthfreq_nuup.csv")


# Helper transforms
def sigmoid(x): return expit(x)  # numerically stable sigmoid
def bounded_from_raw(raw, lo, hi):
    """Map raw real -> (lo,hi) using sigmoid scaling"""
    return lo + (hi - lo) * sigmoid(raw)


# Main algorithm with restrictions
def fit_mixture_hardbounded(df, A,
                                 lambda_mu,
                                 lambda_sigma,
                                 lambda_amp,
                                 lambda_cor,
                                 weight_mu_by_amp=True,
                                 maxiter=300,
                                 verbose=True,
                                 fix_vb_params=None):
    """
    Fit multimodal Gaussians with restrictions:
      - hard-bounded mu for age=1 and age=2
      - cohort mu increase by at least +1 per year
      - cohort sigma increasing with age via positive increments
      - cohort amplitudes restricted within a set interval
    Parameters:
      df: DataFrame with length,year,count
      A: number of age modes
    Returns:
      result dict with mu (A x T), sigma (A x T), amp (A x T), opt_result
    """
    df2 = df.copy()
    agg = df2.groupby(['year','length'], as_index=False).agg({'count':'sum'})
    years = np.sort(agg['year'].unique())
    T = len(years)

    # observations partitioned by year
    obs_by_year = []
    for ti,y in enumerate(years):
        sub = agg[agg['year']==y]
        obs_by_year.append({'lengths': sub['length'].values, 'counts': sub['count'].values})

    # Number of parameters (3 per Gaussian x Number of years + raw)
    per_year_params = 3 * A
    n_params = per_year_params * T + 3  # include raw_k, raw_Linf, raw_t0

    # helper to index blocks
    def idx_block(t):
        start = t * per_year_params
        return start, start + per_year_params



    # initialize parameters per year
    ################################
    
    x0 = np.zeros(n_params)
    
    # initialize per-year blocks
    for ti in range(T):
        
        start, end = idx_block(ti)
        
        # mu raw:
        def raw_from_target(target, lo, hi):
            frac = (target - lo) / (hi - lo)
            frac = np.clip(frac, 1e-6, 1 - 1e-6)
            return np.log(frac / (1-frac))
        p_mu1_raw = raw_from_target(12, 10, 17)  # First peak expected between 10-20 cm, guess: 12 cm
        p_mu2_raw = raw_from_target(23, 17, 24)  # Second peak expected between 20-27 cm, guess: 23 cm
        x0[start + 0] = p_mu1_raw
        x0[start + 1] = p_mu2_raw
        # deltas for remaining ages (set guess to log(6) ~ 1.79)
        for a in range(2, A):
            x0[start + 2 + (a-2)] = np.log(6.0)  # positive increment

        # sigma raw: 
        p_sig1_raw = raw_from_target(2.0, 0.5, 8.0) # Set sigma1 between 0.8..4.0, guess: 2.0 cm
        x0[start + A + 0] = p_sig1_raw
        for a in range(1, A):
            x0[start + A + a] = np.log(1.2)  # small increments

        # amp logits: initialize decreasing logits
        # set unnormalized weights then take log
        init_weights = np.linspace(1.0, 0.2, A)
        init_weights = init_weights / init_weights.sum()
        logits = np.log(init_weights + 1e-12)
        for a in range(A):
            x0[start + 2*A + a] = logits[a]



    # Unpack values
    def unpack(x):
        mu_mat = np.zeros((A, T))
        sigma_mat = np.zeros((A, T))
        amp_mat = np.zeros((A, T))
        for ti in range(T):
            start, end = idx_block(ti)
            # mu raw block
            p_mu1_raw = x[start + 0]
            p_mu2_raw = x[start + 1]
            mu1 = bounded_from_raw(p_mu1_raw, 10.0, 17.0)
            mu2 = bounded_from_raw(p_mu2_raw, 17.0, 24.0)
            mu_mat[0, ti] = mu1
            mu_mat[1, ti] = mu2
            # remaining mu:s via positive deltas
            for a in range(2, A):
                p_d = x[start + 2 + (a-2)]
                inc = np.exp(p_d)
                mu_mat[a, ti] = mu_mat[a-1, ti] + inc

            # sigma block
            p_sig1_raw = x[start + A + 0]
            s1 = bounded_from_raw(p_sig1_raw, 0.5, 8.0)
            sigma_mat[0, ti] = s1
            for a in range(1, A):
                p_ds = x[start + A + a]
                incs = np.exp(p_ds)
                sigma_mat[a, ti] = sigma_mat[a-1, ti] + incs
                # force to reasonable max
                if sigma_mat[a, ti] > 50:
                    sigma_mat[a, ti] = 50.0

            # amplitude logits -> softmax per year
            logits = x[start + 2*A : start + 3*A]
            amps = softmax(logits)
            amp_mat[:, ti] = amps

        return mu_mat, sigma_mat, amp_mat


    # Calculate penalty values to the fit
    # For sigma and amp penalties, soft borders with ^2 are used to avoid weird behaivor in the algorithm
    def neg_obj(x):
        
        mu_mat, sigma_mat, amp_mat = unpack(x)  # Unpack the three parameters mu, sigma, mat
        pen = 0.0 # Initial penalty
        
        # Likelihood computation (vectorized per year)
        ll = 0.0
        eps = 1e-12
        for ti in range(T):
            Ls = obs_by_year[ti]['lengths']
            Cs = obs_by_year[ti]['counts']
            # pdfs shape (nobs, A)
            pdfs = norm.pdf(Ls[:,None], loc=mu_mat[:,ti][None,:], scale=sigma_mat[:,ti][None,:]) + eps
            mix = pdfs.dot(amp_mat[:,ti]) + eps
            ll += np.sum(Cs * np.log(mix))
        
        # Restriction: mu(m+1,n+1) > mu(m,n)+1
        mu_pen=0.0
        for a in range(A-1):
            for t in range(T-1):
                mu_now = mu_mat[a, t]
                mu_next = mu_mat[a+1, t+1]
                delta = mu_next - (mu_now + 1.0)
                if delta < 0:
                    mu_pen += -delta

        # Restriction: sigma(m+1,n+1) >= sigma(m,n)
        sigma_pen = 0.0
        for a in range(A-1):
            for t in range(T-1):
                s_now = sigma_mat[a, t]
                s_next = sigma_mat[a+1, t+1]
                if s_next < s_now:
                    #sigma_pen += (s_now - s_next)**2
                    sigma_pen += (0.9*s_now - s_next)**2
                    

        # Restriction: 1.3*amp(m-1,n-1) < amp(m,n) < 0.5*amp(m-1,n-1)
        amp_pen = 0.0
        for a in range(A-1):
            for t in range(T-1):
                A_now = amp_mat[a, t] + eps
                A_next = amp_mat[a+1, t+1] + eps
                if A_next > 1.3 * A_now:
                    amp_pen += (np.log(A_next / (1.3 * A_now)))**2
                if A_next < 0.5 * A_now:
                    amp_pen += (np.log((0.5 * A_now) / A_next))**2

        # No correlation between amp and sigma
        penalty_cor = (np.corrcoef(amp_mat.flatten(),sigma_mat.flatten())[0,1])**2

        neg = -ll + lambda_mu*mu_pen + lambda_sigma*sigma_pen + lambda_amp*amp_pen +  lambda_cor*penalty_cor + pen
        return neg
    

    # Initiate the best-fit model:
    ##############################
    
    if verbose:
        print(f"Starting fit: A={A}, years={list(years)}, params={n_params}")
    res = minimize(neg_obj, x0, method='L-BFGS-B', options={'maxiter': maxiter, 'disp': verbose})

    mu_hat, sigma_hat, amp_hat = unpack(res.x)

    return {
        'mu': mu_hat, 'sigma': sigma_hat, 'amp': amp_hat,
        'years': years, 'A': A, 'opt_result': res
        
    }  # end of fit_mixture_hardbounded




# Run the algorithm from here:
##############################

fits = {}
for A in range(4, 12):     # from 4 to 12
    print(f"Fitting model with A={A}")
    res = fit_mixture_hardbounded(df_ghl, A=A,
                           lambda_mu=10.0,      # Scaling the penalty for mu-increment
                           lambda_sigma=10.0,   # Scaling the penalty for sigma-increment
                           lambda_amp=1E3,      # Scaling the penalty for amplitude
                           lambda_cor=1E3,      # Scaling the penalty for amplitude-sigma correlation
                           maxiter=400,
                           verbose=True)
    fits[A] = res


# Save onto files
#################
 
# Create a directory to store the CSVs
output_dir = "matrices_csv"
os.makedirs(output_dir, exist_ok=True)
matrix_keys = ['mu', 'sigma', 'amp']

for key in fits:
    subdict = fits[key] # Get the sub-dictionary for this key
    for k in matrix_keys:
        if k in subdict:
            array = subdict[k]  # Retrieve the fitted data
            array = np.asarray(array)   # Ensure it's a numpy array
            filename = os.path.join(output_dir, f"{k}-{key}.csv")    # Define filename
            np.savetxt(filename, array, delimiter=',', fmt='%.18e') # Save to CSV
            print(f"Saved {key} ({array.shape}) to {filename}")
        else:
            print(f"Key '{key}' not found in subdict")    