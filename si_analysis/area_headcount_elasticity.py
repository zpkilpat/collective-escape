"""Elasticity of the spacing-implied headcount N = area / NND^2 with respect to shoal area, over the 76 density frames of Pacher Data S2.
Run from this folder. Site fixed effects, plain least squares."""
import numpy as np, pandas as pd
d = pd.read_excel('../../code/data_analysis/data/pacher25/sciadv.adt8600_data_s2.xlsx')
d.columns = ['day','time','area','sess','shape','site','ntags','nnd','nnd_mm','pol','bl']
y = np.log(d.area / d.nnd_mm**2); X = np.c_[np.ones(len(d)), np.log(d.area), pd.get_dummies(d.site, drop_first=True).values.astype(float)]
b = np.linalg.lstsq(X, y, rcond=None)[0]; r = y - X @ b; se = np.sqrt(np.diag(r @ r / (len(y) - X.shape[1]) * np.linalg.inv(X.T @ X)))
print('elasticity %.2f [%.2f, %.2f]' % (b[1], b[1] - 1.96*se[1], b[1] + 1.96*se[1]))
