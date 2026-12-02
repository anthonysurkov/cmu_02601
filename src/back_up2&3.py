import numpy as np

# df: one row per single variant, columns position, ddtm, kcat_km
# conservation: position -> fraction of aligned seqs agreeing at that position
# a position is conserved (variant filtered out) when that fraction > tau

# mean activity gain of S_T,A minus that of S_T
def delta_act(df, tau, conservation, x_wt): 
    S_T = df[df.ddtm > 0]
    S_TA = S_T[S_T.position.map(conservation) <= tau]
    if len(S_T) == 0 or len(S_TA) == 0:
        return np.nan
    return (S_TA.kcat_km - x_wt).mean() - (S_T.kcat_km - x_wt).mean()

#fraction of thermostabilizing variants surviving the filter
def y_stat(df, tau, conservation):
    S_T = df[df.ddtm > 0]
    if len(S_T) == 0:
        return np.nan
    return (S_T.position.map(conservation) <= tau).mean()
