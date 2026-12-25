import numpy as np; from mklib import *
x=steady(np.array(37.),np.array(20.),np.array(30.),KPUB)
print('resid',np.abs(rhs(x,KPUB)).max(),'tot',totals(x))
