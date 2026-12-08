import numpy as np
# import scipy.integrate as integrate
import matplotlib.pyplot as plt
from astropy.io import fits
import emcee
import corner

# functions from the source file
from DB1998 import rho_disk, rho_sphere, v2c # the axisymmetric and spherically symmetric density functions
                                             # and the circular velocity squared
from DB1998 import CONSTANTS as dbc # a bunch of constants which i didn't want taking up space

# download from: https://academic.oup.com/mnras/article/528/1/693/7513209#supplementary-data
# Ou et al 2024 The dark matter profile of the Milky Way inferred from its circular velocity curve
# under the section "supplementary data"
filename = "data/spec_plx_dr17_kin_output_new_solar6d_all_AP.fits"
fitsfile = fits.open(filename)

# fitsfile.info()
# fitsfile[1].header

# cylindrical coordinates
RGC = fitsfile[1].data['RGC']
zGC = fitsfile[1].data['zGC']
vR = fitsfile[1].data['vr']
vphi = fitsfile[1].data['vphi']
vz = fitsfile[1].data['vz']

vphi_err = fitsfile[1].data['e_vphi']

# we cut down the data to be contained in the disk using the same conditions as Dehnen and Binney 1998
# there were some stars with crazy azimuthal velocities, so we removed some outliers
# this will reduce the number of data points to ~17,000
cuts = (np.abs(vz)<100) & (np.abs(vR)<30) & (np.abs(zGC)<.5) & (RGC>=5) & (100<np.abs(vphi)) & (np.abs(vphi)<300)

# priors
def log_prior(theta):
    # sum of characteristic disk surface densities
    # bulge scale density
    # halo scale density
    # negative halo inner profile
    # negative halo outer profile
    # halo scale radius
    # SigmaDtot, rho0b, rho0h, yh, Bh, r0h = theta
    rho0h,yh,Bh,r0h=theta
    
    # local surface disk density
    # s0 = SigmaDtot/dbc().s

    # most of these are just so that the numbers don't come out absurd
    # only the `yh` and `s0` priors come from Dehnen and Binney 1998
    # priors = 5>r0h>0 and Bh>=1 and -2<=yh<=gamma_bulge and 1000*10**6>=s0*dbc().SU>=40*10**6 and 10000>rho0b>0 and 10000>rho0h>0
    priors = 5>r0h>0 and Bh>=1 and -2<=yh<=gamma_bulge and 10000>rho0h>0

    if priors: return 0.0

    return -np.inf

# parameters of the disk to be passed thru `v2c`
pd_thin = (dbc().Sdthin,0.0,dbc().RD,dbc().zd_thin)
pd_thick = (dbc().Sdthick,0.0,dbc().RD,dbc().zd_thick)
pd_ISM = (dbc().SdISM,dbc().RM,dbc().RISM,dbc().zd_ISM)
ps_bulge = (dbc().rho0_bulge,dbc().r0_bulge,dbc().gamma_bulge,dbc().beta_bulge,dbc().rt_bulge,dbc().q_bulge)

q_thin = dbc().zd_thin/dbc().RD
q_thick = dbc().zd_thick/dbc().RD
q_ISM = dbc().zd_ISM/dbc().RISM# likelihood

def log_likelihood(theta,x,y,yerr):
    # SigmaDtot,rho0h,yh,Bh,r0h=theta
    rho0h,yh,Bh,r0h=theta

    ps_halo = (rho0h,r0h,yh,Bh,dbc().rt_halo,dbc().q_halo)

    # prediction from the model
    # sum of all of the circular velocities
    mu = np.array([ np.sqrt( v2c(R,ps_halo[-1],rho_sphere,ps_halo) + v2c(R,ps_bulge[-1],rho_sphere,ps_bulge) + v2c(R,q_thin,rho_disk,pd_thin) + v2c(R,q_thick,rho_disk,pd_thick) + v2c(R,q_ISM,rho_disk,pd_ISM) ) for R in x]) * dbc().to_kms
    
    return -.5 * np.sum((y-mu)**2/yerr**2)

def log_posterior(theta,x,y,yerr):
    lp=log_prior(theta)
    if not np.isfinite(lp): return -np.inf
    return lp+log_likelihood(theta,x,y,yerr)

# now we run MCMC
ndim=4
nwalkers=32

# these guesses come from Dehnen and Binney 1998 and some test runs
theta_guess = [3000,-1.8,3.0,3.8]
guess_sigma = [100,.05,.2,.1]

# initial positions
pos = (np.diag(theta_guess)@np.ones((ndim,nwalkers)) + np.diag(guess_sigma)@np.random.randn(ndim,nwalkers)).T

# 200 steps should take ~30-40 mins after we slice
nsteps=200
slicer=100 # we need to reduce the data about O(100) points otherwise it will take way too long
sampler=emcee.EnsembleSampler(nwalkers,ndim,log_posterior,args=(RGC[cuts][::slicer],=vphi[cuts][::slicer],vphi_err[cuts][::slicer]))
_ = sampler.run_mcmc(pos,nsteps,progress=True)

# look at the chains
# code taken from lecture 7
figwalkers,axes = plt.subplots(ndim, sharex=True, layout="constrained")
samples=sampler.get_chain()
labels=["rho0_h","gamma_h","beta_h","r0_h"]
for i in range(ndim):
    ax = axes[i]
    ax.plot(samples[:, :, i], "k", alpha=.3, rasterized=True)
    ax.set_xlim(0,nsteps); ax.set_ylabel(labels[i])
axes[-1].set_xlabel("step number")
plt.savefig("walkers.pdf")

# the corner plot
figcorner = corner.corner(sampler.get_chain(flat=True),labels=labels)
corner.corner.savefig("corner.pdf")








